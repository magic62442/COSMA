#pragma once

#include "graph.h"

#include <cstddef>
#include <vector>

namespace maxclique {

std::vector<std::vector<VertexID>> enumerate_maximum_cliques(const Query &query, std::size_t limit = 100);

} // namespace maxclique
