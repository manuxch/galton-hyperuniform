# galton-hyperuniform: hyperGalton2D simulator (src/), analysis tools (tools/, no Box2D) and tests.
#
#   cmake -S . -B build          # configure (Release by default)
#   cmake --build build -j       # build; executables go to bin/
#   ctest --test-dir build       # tests
#
# Options:
#   -DBOX2D_ROOT=/path            use a local Box2D 3.2.x source tree instead of fetching the tag v3.2.0
#   -DBOX2D_BUILD_DIR=/path       with BOX2D_ROOT: its build tree, double precision (default ${BOX2D_ROOT}/build-double)
#   -DFETCHCONTENT_SOURCE_DIR_BOX2D=/path   fetch nothing: build the Box2D sources in /path (offline use)
#   -DHYPERGALTON_ALLOW_SINGLE=ON accept a single-precision Box2D build (not for production)
#   -DHYPERGALTON_NATIVE=OFF      build without -march=native (cluster login nodes)

cmake_minimum_required(VERSION 3.21)
project(hyperGalton2D VERSION 1.0.0 LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

option(HYPERGALTON_NATIVE "Compile with -march=native" ON)
# A static, portable build to copy to a cluster: -DHYPERGALTON_STATIC=ON -DHYPERGALTON_NATIVE=OFF
# (a -march=native binary may stop with "illegal instruction" on nodes with another CPU).
option(HYPERGALTON_STATIC "Link the executables statically" OFF)
if(HYPERGALTON_STATIC AND HYPERGALTON_NATIVE)
  message(WARNING "HYPERGALTON_STATIC with HYPERGALTON_NATIVE: the binary only runs on CPUs like this one")
endif()

set(HG_BIN_DIR ${PROJECT_SOURCE_DIR}/bin CACHE PATH "Output directory of the executables")
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${HG_BIN_DIR})

# ---------------------------------------------------------------------------
# Box2D 3.2.0, with double-precision positions (BOX2D_DOUBLE_PRECISION=ON), which hyperGalton2D
# requires: with float positions the per-step displacement (~1e-3 d) is rounded systematically
# against the float resolution of x and the trajectories drift. Box2D 3.2 is not packaged in
# Debian, so by default CMake fetches the official tag v3.2.0 and builds it here (see
# cmake/Box2D.cmake). To use a local tree instead, pass -DBOX2D_ROOT=<source tree> (and
# -DBOX2D_BUILD_DIR=<its double-precision build tree>, default ${BOX2D_ROOT}/build-double).
# ---------------------------------------------------------------------------
set(BOX2D_ROOT "" CACHE PATH "Optional local Box2D 3.2 source tree (default: fetch the tag v3.2.0)")
set(BOX2D_BUILD_DIR "" CACHE PATH "Build tree of BOX2D_ROOT, double precision (default ${BOX2D_ROOT}/build-double)")
option(HYPERGALTON_ALLOW_SINGLE "Accept a single-precision Box2D build (positions lose accuracy)" OFF)
include(${PROJECT_SOURCE_DIR}/cmake/Box2D.cmake)

# Common warnings and optimisation flags for every target of the project.
add_library(hg_flags INTERFACE)
target_compile_options(hg_flags INTERFACE -Wall -Wextra -Wpedantic -Wshadow -Wconversion
                                          -Wno-sign-conversion)
if(CMAKE_BUILD_TYPE STREQUAL "Release" AND HYPERGALTON_NATIVE)
  target_compile_options(hg_flags INTERFACE -march=native)
endif()
if(HYPERGALTON_STATIC)
  target_link_options(hg_flags INTERFACE -static)
endif()
if(CMAKE_BUILD_TYPE STREQUAL "Debug")
  target_compile_options(hg_flags INTERFACE -fsanitize=address,undefined)
  target_link_options(hg_flags INTERFACE -fsanitize=address,undefined)
endif()

enable_testing()

add_subdirectory(src)
add_subdirectory(tools)
add_subdirectory(tests)
