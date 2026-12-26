# Simulator hyperGalton2D (see README.md).

# git_version.hpp defines HG_GIT_HASH (with a -dirty suffix for uncommitted changes). It is
# regenerated on every build but only rewritten when it changes.
set(GIT_VERSION_HPP ${CMAKE_CURRENT_BINARY_DIR}/git_version.hpp)
add_custom_target(git_version
  COMMAND ${CMAKE_COMMAND} -DSRC_DIR=${PROJECT_SOURCE_DIR} -DOUT_FILE=${GIT_VERSION_HPP}
          -P ${PROJECT_SOURCE_DIR}/cmake/GitVersion.cmake
  BYPRODUCTS ${GIT_VERSION_HPP}
  COMMENT "git version"
  VERBATIM)

# Modules without Box2D: also used by the analysis tools.
add_library(hg_io STATIC
  dispersion.cpp
  event_driven.cpp
  lattice.cpp
  rsa.cpp
  obstacles_io.cpp
  params.cpp
  species.cpp
  static_shapes.cpp
  sha256.cpp
  text.cpp
  trajectory_io.cpp
  array_structure.cpp
  trap_visits.cpp
  matched_fluid.cpp
  trap_bias.cpp)
target_include_directories(hg_io PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
find_package(Threads REQUIRED)
target_link_libraries(hg_io PUBLIC hg_flags Threads::Threads)

# Modules that need Box2D.
add_library(hg_core STATIC
  board_builder.cpp
  calibration.cpp
  collision_filter.cpp
  contact_model.cpp
  injector.cpp
  periodic.cpp
  simulation.cpp
  version.cpp)
target_include_directories(hg_core PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}
                                   PRIVATE ${CMAKE_CURRENT_BINARY_DIR})
target_compile_definitions(hg_core PRIVATE HG_VERSION="${PROJECT_VERSION}")
target_link_libraries(hg_core PUBLIC hg_io box2d)
add_dependencies(hg_core git_version)

add_executable(hyperGalton2D main.cpp)
target_link_libraries(hyperGalton2D PRIVATE hg_core)
