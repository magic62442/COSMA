cmake_minimum_required(VERSION 3.10)
project(orcost_release LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS ON)

find_package(Threads REQUIRED)
include(CheckCXXCompilerFlag)
check_cxx_compiler_flag("-mavx2" ORCOST_HAS_AVX2)

set(INTERSECTION_AVX2 0)
if(ORCOST_HAS_AVX2)
  set(INTERSECTION_AVX2 1)
endif()
configure_file(include/config.h.in generated/config.h @ONLY)

add_library(orcost_utility STATIC src/utility/query_graph_algorithms.cpp)
target_include_directories(orcost_utility PUBLIC
  include
  "${CMAKE_CURRENT_BINARY_DIR}/generated")
target_link_libraries(orcost_utility PUBLIC Threads::Threads)
target_compile_options(orcost_utility PRIVATE -O3 -Wall -Wextra -Wpedantic)
if(ORCOST_HAS_AVX2)
  target_compile_options(orcost_utility PUBLIC -mavx2)
endif()

add_executable(orcost src/orcost.cpp)
target_link_libraries(orcost PRIVATE orcost_utility)
target_compile_options(orcost PRIVATE -O3 -Wall -Wextra -Wpedantic)

add_executable(orcost_large src/orcost.cpp)
target_link_libraries(orcost_large PRIVATE orcost_utility)
target_compile_definitions(orcost_large PRIVATE LARGE_QUERY)
target_compile_options(orcost_large PRIVATE -O3 -Wall -Wextra -Wpedantic)

add_executable(eoc_preprocess
  src/eoc_preprocess.cpp
  src/eoc_support.cpp)
target_include_directories(eoc_preprocess PRIVATE include)
target_compile_options(eoc_preprocess PRIVATE -O3 -Wall -Wextra -Wpedantic)

set_target_properties(orcost orcost_large eoc_preprocess PROPERTIES
  RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin")
