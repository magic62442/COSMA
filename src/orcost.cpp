#include "api.h"
#include "cfl.h"
#include "graph.h"
#include "orbit.h"
#include "order.h"
#include "search.h"

#include <atomic>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <future>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace fs = std::filesystem;

namespace {

inline constexpr std::size_t kOrderingBeamWidth = 10000;
inline constexpr uint32_t kIndependentVertexOptimizationLimit = 64;

struct Options {
    bool cfl_filter{false};
    fs::path data_graph;
    fs::path eoc_file;
    fs::path query_graph;
    fs::path query_list;
    fs::path output_dir{"results"};
    uint64_t output_limit{100000};
    uint32_t timeout_seconds{3600};
};

struct QueryTask {
    std::string name;
    fs::path path;
};

struct OrbitResources {
    orbit::DataGraph data_graph;
    std::vector<orbit::EdgeID> reverse_edge_id;
    orbit::PreparedOrbitResources counts;
};

struct RunResult {
    bool timed_out{false};
    bool filter_succeeded{false};
    uint64_t matches{0};
    double filter_ms{0.0};
    double order_ms{0.0};
    double enumeration_ms{0.0};
    Order order;
};

[[noreturn]] void Fail(const std::string& message) {
    throw std::runtime_error(message);
}

void PrintUsage(const char* program) {
    std::cerr
        << "Usage:\n"
        << "  " << program << " DATA QUERY --data-edge-orbit EOC [options]\n"
        << "  " << program << " DATA --query-list FILE --data-edge-orbit EOC [options]\n\n"
        << "Options:\n"
        << "  --filter eoc|cfl   Candidate filter (default: eoc)\n"
        << "  --output-limit N   Stop after N matches (default: 100000)\n"
        << "  --timeout N        Enumeration timeout in seconds (default: 3600)\n"
        << "  --output-dir DIR   CSV output directory (default: results)\n";
}

uint64_t ParseUInt64(const std::string& text, const std::string& flag) {
    std::size_t parsed = 0;
    const uint64_t value = std::stoull(text, &parsed);
    if (parsed != text.size()) Fail("invalid value for " + flag + ": " + text);
    return value;
}

Options ParseOptions(int argc, char** argv) {
    if (argc < 2) Fail("missing data graph");
    Options options;
    options.data_graph = argv[1];
    for (int i = 2; i < argc; ++i) {
        const std::string arg = argv[i];
        auto value = [&](const std::string& flag) -> std::string {
            if (++i >= argc) Fail("missing value for " + flag);
            return argv[i];
        };
        if (arg == "--data-edge-orbit") options.eoc_file = value(arg);
        else if (arg == "--filter") {
            const auto mode = value(arg);
            if (mode != "eoc" && mode != "cfl") Fail("unknown filter: " + mode);
            options.cfl_filter = mode == "cfl";
        }
        else if (arg == "--query-list") options.query_list = value(arg);
        else if (arg == "--output-limit") options.output_limit = ParseUInt64(value(arg), arg);
        else if (arg == "--timeout") {
            const uint64_t seconds = ParseUInt64(value(arg), arg);
            if (seconds > std::numeric_limits<uint32_t>::max()) Fail("timeout is too large");
            options.timeout_seconds = static_cast<uint32_t>(seconds);
        } else if (arg == "--output-dir") options.output_dir = value(arg);
        else if (arg.rfind("--", 0) == 0) Fail("unknown option: " + arg);
        else if (options.query_graph.empty()) options.query_graph = arg;
        else Fail("only one positional query graph is allowed");
    }

    if (options.eoc_file.empty()) Fail("--data-edge-orbit is required");
    if (options.query_graph.empty() == options.query_list.empty()) {
        Fail("specify exactly one query graph or --query-list");
    }
    if (options.output_limit == 0) Fail("--output-limit must be positive");
    if (options.timeout_seconds == 0) Fail("--timeout must be positive");
    for (const auto& [label, path] : std::vector<std::pair<std::string, fs::path>>{
             {"data graph", options.data_graph}, {"EOC file", options.eoc_file}}) {
        if (!fs::is_regular_file(path)) Fail(label + " does not exist: " + path.string());
    }
    return options;
}

std::string Trim(std::string text) {
    const auto first = text.find_first_not_of(" \t\r\n");
    if (first == std::string::npos) return {};
    const auto last = text.find_last_not_of(" \t\r\n");
    return text.substr(first, last - first + 1);
}

std::vector<QueryTask> LoadQueryTasks(const Options& options) {
    std::vector<QueryTask> tasks;
    auto add = [&](fs::path path) {
        if (path.is_relative() && !options.query_list.empty()) {
            path = options.query_list.parent_path() / path;
        }
        if (!fs::is_regular_file(path)) Fail("query graph does not exist: " + path.string());
        tasks.push_back({path.stem().string(), fs::absolute(path)});
    };

    if (!options.query_graph.empty()) {
        add(options.query_graph);
        return tasks;
    }

    std::ifstream input(options.query_list);
    if (!input) Fail("cannot open query list: " + options.query_list.string());
    std::string line;
    while (std::getline(input, line)) {
        line = Trim(line);
        if (!line.empty() && line.front() != '#') add(line);
    }
    if (tasks.empty()) Fail("query list contains no query graphs");
    return tasks;
}

OrbitResources LoadOrbitResources(const Graph& data, const Options& options) {
    OrbitResources resources;
    resources.data_graph = orbit::DataGraph::FromGraph(data);
    if (!options.cfl_filter) resources.reverse_edge_id = orbit::BuildReverseEdgeId(resources.data_graph);
    resources.counts.edgeOrbit = orbit::LoadEdgeOrbitStore(options.eoc_file.string(),
        options.cfl_filter, resources.data_graph.getNumEdges());
    return resources;
}

bool BuildCandidateSpace(const Graph& data, const Query& query, CandidateParam& candidates,
                         OrbitResources& resources, bool use_cfl) {
    if (use_cfl) {
        if (!cfl::Filter(data, query, candidates)) return false;
        orbit::BuildCandidateEdges(data, query, candidates, resources.data_graph);
        return true;
    }
    const orbit::QueryOrbitResources query_resources =
        orbit::PrepareQueryOrbitResources(query);
    orbit::EdgeOrbitPassBits pass_bits;
    if (!orbit::FilterOrbitBitsetPreparedReleaseEOC(
            data, query, candidates, resources.counts, query_resources,
            resources.reverse_edge_id, &resources.data_graph, &pass_bits)) {
        orbit::ReleaseOrbitResources(resources.counts);
        return false;
    }
    orbit::ReleaseOrbitResources(resources.counts);
    orbit::BuildCandidateEdges(data, query, candidates, resources.data_graph, &pass_bits);
    return true;
}

RunResult RunQuery(const Graph& data, const Query& query,
                   const Options& options, OrbitResources& resources) {
    if (query.getVertexCnt() == 0) Fail("empty query graphs are not supported");
    if (query.getVertexCnt() > MAX_QUERY_VERTEX) {
        Fail("query has " + std::to_string(query.getVertexCnt()) +
             " vertices, but this binary supports at most " +
             std::to_string(MAX_QUERY_VERTEX));
    }

    RunResult result;
    CandidateParam candidates(data, query);
    const auto filter_start = std::chrono::steady_clock::now();
    result.filter_succeeded = BuildCandidateSpace(data, query, candidates, resources, options.cfl_filter);
    result.filter_ms = std::chrono::duration<double, std::milli>(
                           std::chrono::steady_clock::now() - filter_start)
                           .count();
    if (!result.filter_succeeded) return result;

    const auto order_start = std::chrono::steady_clock::now();
    Order_DensityOrbitWhiteOrbitProduct(
        data, query, candidates, result.order, kOrderingBeamWidth);
    result.order_ms = std::chrono::duration<double, std::milli>(
                          std::chrono::steady_clock::now() - order_start)
                          .count();

    const IntersectCachePlan cache_plan = BuildIntersectCachePlan(query, result.order);
    const BlackWhitePlan independent_plan = build_black_white_plan(query, result.order);
    Config config;
    config.can = &candidates;

    std::atomic<bool> stop{false};
    auto future = std::async(std::launch::async, [&] {
        std::size_t matches = 0;
        double elapsed = 0.0;
        if (query.getVertexCnt() < kIndependentVertexOptimizationLimit) {
            explore_intersection_no_encoding_intersect_cache_black_white(
                data, query, cache_plan, independent_plan, config,
                elapsed, matches, stop, options.output_limit);
        } else {
            elapsed = Enumerate(data, query, cache_plan, config, matches, stop, options.output_limit);
        }
        return std::pair{static_cast<uint64_t>(matches), elapsed};
    });

    if (future.wait_for(std::chrono::seconds(options.timeout_seconds)) == std::future_status::timeout) {
        result.timed_out = true;
        stop.store(true);
    }
    const auto [matches, elapsed] = future.get();
    result.matches = matches;
    result.enumeration_ms = elapsed;
    return result;
}

std::string JoinOrder(const Order& order) {
    std::ostringstream output;
    for (std::size_t i = 0; i < order.size(); ++i) {
        if (i != 0) output << ' ';
        output << order[i];
    }
    return output.str();
}

void WriteResult(const Options& options, const std::string& data_name,
                 const QueryTask& task, const RunResult& result) {
    fs::create_directories(options.output_dir);
    const fs::path output = options.output_dir / (data_name + "_" + task.name + ".csv");
    std::ofstream out(output);
    if (!out) Fail("cannot write result: " + output.string());
    out << "data,query,filter_ok,timed_out,filter_ms,order_ms,enumeration_ms,matches,output_limit,order\n";
    out << std::fixed << std::setprecision(3)
        << data_name << ',' << task.name << ','
        << (result.filter_succeeded ? 1 : 0) << ',' << (result.timed_out ? 1 : 0) << ','
        << result.filter_ms << ',' << result.order_ms << ',' << result.enumeration_ms << ','
        << result.matches << ',' << options.output_limit << ",\"" << JoinOrder(result.order)
        << "\"\n";
    std::cout << std::fixed << std::setprecision(3)
              << task.name << ": matches=" << result.matches
              << ", filter=" << result.filter_ms << " ms"
              << ", order=" << result.order_ms << " ms"
              << ", enumeration=" << result.enumeration_ms << " ms"
              << (result.timed_out ? " (timeout)" : "") << '\n';
}

}  // namespace

int main(int argc, char** argv) {
    try {
        const Options options = ParseOptions(argc, argv);
        const std::vector<QueryTask> tasks = LoadQueryTasks(options);
        Graph data;
        data.Load(options.data_graph.string());
        const std::string data_name = options.data_graph.stem().string();

        for (const QueryTask& task : tasks) {
            Query query;
            query.Load(task.path.string());
            OrbitResources resources = LoadOrbitResources(data, options);
            const RunResult result = RunQuery(data, query, options, resources);
            WriteResult(options, data_name, task, result);
        }
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "Error: " << error.what() << '\n';
        PrintUsage(argv[0]);
        return 1;
    }
}
