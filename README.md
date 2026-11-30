# COSMA

COSMA uses precomputed small-pattern counts to guide subgraph matching. It filters candidate vertices and edges using edge orbit counts, then selects a matching order using global pattern counts. During enumeration, exact nogoods prune branches that would repeat a failed search.

The matching implementation draws on the [SIGMOD 2026 experimental study](https://github.com/Orrinn/SubgraphMatching).
The EOC preprocessor is adapted from SCOPE.

## Included programs

- `eoc_preprocess`: computes the 68 edge orbit count statistics for graphlets with at most five vertices and writes the global small-pattern counts needed by statistical ordering into the same binary file.
- `orcost`: runs COSMA for query graphs with at most 64 vertices.
- `orcost_large`: uses the same algorithm with larger search masks and supports query graphs with at most 256 vertices.

## Requirements

- CMake 3.10 or newer
- A C++17 compiler

AVX2 intersection is enabled automatically when the compiler supports `-mavx2`.

## Build

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
```

On Apple Silicon, if the installed CMake executable itself runs under Rosetta,
add `-DCMAKE_OSX_ARCHITECTURES=arm64` to obtain a native binary for timing.

## Input format

Query graphs must be connected. Both data and query graphs use the following undirected graph format:

```text
t <number_of_vertices> <number_of_edges>
v <vertex_id> <label_id> <degree>
...
e <endpoint_1> <endpoint_2>
...
```

Vertex IDs must be `0, ..., |V|-1`. Self-loops and parallel edges are not supported. EOC preprocessing uses graph topology. Candidate initialization uses vertex labels and neighborhood label frequencies (NLF). The data graph passed to COSMA must be exactly the graph used to generate its EOC file.

## Run

First compute the reusable offline statistics:

```sh
./build/bin/eoc_preprocess DATA.graph DATA.eoc
```

The `EOCGLB02` trailer stores the number of injective mappings for each pattern. To use a graph with an older `EOCGLB01` file, regenerate its statistics with the command above.

Run one query:

```sh
./build/bin/orcost DATA.graph QUERY.graph \
  --data-edge-orbit DATA.eoc \
  --output-limit 100000 \
  --timeout 3600 \
  --output-dir results
```

Use `orcost_large` instead of `orcost` for queries with more than 64 vertices.

A query-list file may be supplied instead of one query. Each nonempty, non-comment line is a query path; relative paths are resolved against the list file's directory.

```sh
./build/bin/orcost DATA.graph --query-list queries.txt \
  --data-edge-orbit DATA.eoc --output-dir results
```

The timeout applies to enumeration. Each query produces one CSV file containing filtering status, timeout status, phase times, match count, output limit, and selected matching order.

## Paper configurations

The default path uses NLF initialization and EOC bitset filtering, statistical ordering
with maximum pattern size 5 and beam width 10,000, and cached-intersection
enumeration with exact nogoods (maximum support size 8). Queries with fewer
than 64 vertices also use delayed enumeration of independent vertices.

For the overall comparison, use each dense or sparse list of 100 queries and
`--output-limit 100000000 --timeout 300`. Use 600 seconds on LiveJournal.
The varying-query-size experiment uses `--output-limit 100000 --timeout 300`.
The labeled workloads use CFL filtering with the same statistical ordering
and enumeration. Generate the EOC file from the labeled data graph as above,
then run:

```sh
./build/bin/orcost DATA.graph --query-list queries.txt --filter cfl \
  --data-edge-orbit DATA.eoc --output-limit 100000000 --timeout 300 \
  --output-dir labeled-results
```

The CFL path reads the global-count trailer for ordering and skips the
per-edge orbit rows. The default filter is `eoc` for both single queries and lists.
For the full experimental graphs and query lists, contact the paper authors
at [qyli@se.cuhk.edu.hk](mailto:qyli@se.cuhk.edu.hk).

## Smoke test

The test builds the EOC file for a five-clique, matches a triangle, and verifies the expected 60 isomorphisms:

```sh
./tests/smoke_test.sh build
```

With Python 3, run `python3 tests/test_release.py build` to check mapping counts,
both filters, large-query boundaries, and rejection of legacy statistics.
