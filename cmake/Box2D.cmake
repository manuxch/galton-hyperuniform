# Box2D 3.2.0 for hyperGalton2D. Included from the top-level CMakeLists.txt; defines the target `box2d`
# with BOX2D_DOUBLE_PRECISION propagated to its users, or stops if the build is single precision
# (unless -DHYPERGALTON_ALLOW_SINGLE=ON).
#
# Two sources, same result:
#   * default: FetchContent of https://github.com/erincatto/box2d at the tag v3.2.0
#     (commit 178495ba35695aefe9c321e569d2277f06db3b90), built inside this build tree with the
#     options below. Needs network at the first configure, or -DFETCHCONTENT_SOURCE_DIR_BOX2D=<a
#     checkout of that tag> to build offline.
#   * BOX2D_ROOT given: a local source tree with its own double-precision build tree
#     (BOX2D_BUILD_DIR, default ${BOX2D_ROOT}/build-double), as in the original development setup.

if(BOX2D_ROOT)
  if(NOT BOX2D_BUILD_DIR)
    set(BOX2D_BUILD_DIR "${BOX2D_ROOT}/build-double")
  endif()
  find_path(HG_BOX2D_INCLUDE_DIR NAMES box2d/box2d.h HINTS ${BOX2D_ROOT}
            PATH_SUFFIXES include NO_DEFAULT_PATH NO_CACHE)
  find_library(HG_BOX2D_LIBRARY NAMES box2d HINTS ${BOX2D_BUILD_DIR}
               PATH_SUFFIXES src lib lib64 NO_DEFAULT_PATH NO_CACHE)
  if(NOT HG_BOX2D_INCLUDE_DIR OR NOT HG_BOX2D_LIBRARY)
    message(FATAL_ERROR "Box2D not found (headers under ${BOX2D_ROOT}/include, library under "
                        "${BOX2D_BUILD_DIR}/src). Pass -DBOX2D_ROOT=... and -DBOX2D_BUILD_DIR=..., "
                        "or leave BOX2D_ROOT empty to fetch Box2D v3.2.0.")
  endif()
  # Whether the build tree uses double-precision positions is read from its CMakeCache.txt, since
  # headers and library must agree.
  set(BOX2D_IS_DOUBLE OFF)
  if(EXISTS "${BOX2D_BUILD_DIR}/CMakeCache.txt")
    file(STRINGS "${BOX2D_BUILD_DIR}/CMakeCache.txt" _b2d_double REGEX "^BOX2D_DOUBLE_PRECISION:BOOL=ON$")
    if(_b2d_double)
      set(BOX2D_IS_DOUBLE ON)
    endif()
  endif()
  add_library(box2d STATIC IMPORTED)
  set_target_properties(box2d PROPERTIES
    IMPORTED_LOCATION ${HG_BOX2D_LIBRARY}
    INTERFACE_INCLUDE_DIRECTORIES ${HG_BOX2D_INCLUDE_DIR})
  if(BOX2D_IS_DOUBLE)
    set_property(TARGET box2d APPEND PROPERTY INTERFACE_COMPILE_DEFINITIONS BOX2D_DOUBLE_PRECISION)
  endif()
  set(HG_BOX2D_DESCRIPTION "${HG_BOX2D_LIBRARY} (${HG_BOX2D_INCLUDE_DIR})")
else()
  include(FetchContent)
  # Options of the Box2D build: the same as the development build (static library, double
  # precision, no samples, unit tests, benchmarks or documentation). BOX2D_DOUBLE_PRECISION is a
  # default, not forced, so that -DBOX2D_DOUBLE_PRECISION=OFF reaches the check below.
  set(BOX2D_DOUBLE_PRECISION ON CACHE BOOL "Box2D positions in double precision")
  set(BOX2D_SAMPLES OFF CACHE BOOL "" FORCE)
  set(BOX2D_UNIT_TESTS OFF CACHE BOOL "" FORCE)
  set(BOX2D_BENCHMARKS OFF CACHE BOOL "" FORCE)
  set(BOX2D_DOCS OFF CACHE BOOL "" FORCE)
  set(BUILD_SHARED_LIBS OFF CACHE BOOL "" FORCE)
  FetchContent_Declare(box2d
    GIT_REPOSITORY https://github.com/erincatto/box2d.git
    GIT_TAG v3.2.0
    GIT_SHALLOW TRUE)
  FetchContent_MakeAvailable(box2d)
  set(BOX2D_IS_DOUBLE OFF)
  if(BOX2D_DOUBLE_PRECISION)
    set(BOX2D_IS_DOUBLE ON)
  endif()
  set(HG_BOX2D_DESCRIPTION "fetched v3.2.0")
endif()

if(NOT BOX2D_IS_DOUBLE AND NOT HYPERGALTON_ALLOW_SINGLE)
  message(FATAL_ERROR
    "The Box2D build uses single-precision positions. With dt = 1e-3 the per-step displacement is "
    "~1e-3 d, comparable to the float resolution of x at a few tens of d, so positions drift "
    "systematically. Use BOX2D_DOUBLE_PRECISION=ON (the default when Box2D is fetched), or build "
    "the tree given in BOX2D_ROOT with it, or pass -DHYPERGALTON_ALLOW_SINGLE=ON to accept it.")
endif()
message(STATUS "Box2D: ${HG_BOX2D_DESCRIPTION}, double precision: ${BOX2D_IS_DOUBLE}")
