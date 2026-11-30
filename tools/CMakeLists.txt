# Analysis tools: no Box2D, only the hg_io library.

add_executable(galton_stats galton_stats.cpp)
target_link_libraries(galton_stats PRIVATE hg_io)
# git_version.hpp is generated in the build tree of src/.
target_include_directories(galton_stats PRIVATE ${PROJECT_BINARY_DIR}/src)
target_compile_definitions(galton_stats PRIVATE HG_VERSION="${PROJECT_VERSION}")
add_dependencies(galton_stats git_version)

add_executable(make_lattice make_lattice.cpp)
target_link_libraries(make_lattice PRIVATE hg_io)
target_compile_definitions(make_lattice PRIVATE HG_VERSION="${PROJECT_VERSION}")

add_executable(make_rsa make_rsa.cpp)
target_link_libraries(make_rsa PRIVATE hg_io)
target_compile_definitions(make_rsa PRIVATE HG_VERSION="${PROJECT_VERSION}")

add_executable(event_galton event_galton.cpp)
target_link_libraries(event_galton PRIVATE hg_io)
target_include_directories(event_galton PRIVATE ${PROJECT_BINARY_DIR}/src)
target_compile_definitions(event_galton PRIVATE HG_VERSION="${PROJECT_VERSION}")
add_dependencies(event_galton git_version)

add_executable(traj_convert traj_convert.cpp)
target_link_libraries(traj_convert PRIVATE hg_io)

add_executable(array_stats array_stats.cpp)
target_link_libraries(array_stats PRIVATE hg_io)
target_include_directories(array_stats PRIVATE ${PROJECT_BINARY_DIR}/src)
target_compile_definitions(array_stats PRIVATE HG_VERSION="${PROJECT_VERSION}")
add_dependencies(array_stats git_version)

add_executable(make_fluid make_fluid.cpp)
target_link_libraries(make_fluid PRIVATE hg_io)
target_include_directories(make_fluid PRIVATE ${PROJECT_BINARY_DIR}/src)
target_compile_definitions(make_fluid PRIVATE HG_VERSION="${PROJECT_VERSION}")
add_dependencies(make_fluid git_version)

add_executable(separate_traps separate_traps.cpp)
target_link_libraries(separate_traps PRIVATE hg_io)
target_include_directories(separate_traps PRIVATE ${PROJECT_BINARY_DIR}/src)
target_compile_definitions(separate_traps PRIVATE HG_VERSION="${PROJECT_VERSION}")
add_dependencies(separate_traps git_version)
