# Tests (ctest). Test executables stay in the build tree, not in bin/.
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})

add_executable(test_params test_params.cpp)
target_link_libraries(test_params PRIVATE hg_io)
add_test(NAME params COMMAND test_params ${PROJECT_SOURCE_DIR}/examples/params.in
                                         ${CMAKE_CURRENT_SOURCE_DIR}/data)

add_executable(test_obstacles_io test_obstacles_io.cpp)
target_link_libraries(test_obstacles_io PRIVATE hg_io)
add_test(NAME obstacles_io COMMAND test_obstacles_io ${PROJECT_SOURCE_DIR}/examples/example_obstacles.obs)

add_executable(test_progress test_progress.cpp)
target_link_libraries(test_progress PRIVATE hg_io)
add_test(NAME progress COMMAND test_progress)

add_executable(test_sha256 test_sha256.cpp)
target_link_libraries(test_sha256 PRIVATE hg_io)
add_test(NAME sha256 COMMAND test_sha256)

add_executable(test_restitution test_restitution.cpp)
target_link_libraries(test_restitution PRIVATE hg_core)
add_test(NAME restitution COMMAND test_restitution ${PROJECT_SOURCE_DIR}/examples/params.in)

add_executable(test_board test_board.cpp)
target_link_libraries(test_board PRIVATE hg_core)
add_test(NAME board COMMAND test_board ${PROJECT_SOURCE_DIR}/examples/params.in
                                       ${PROJECT_SOURCE_DIR}/examples/example_obstacles.obs)

add_executable(test_dense test_dense.cpp)
target_link_libraries(test_dense PRIVATE hg_core)
add_test(NAME dense COMMAND test_dense ${PROJECT_SOURCE_DIR}/examples/params.in
                                       ${PROJECT_SOURCE_DIR}/examples/example_obstacles.obs)

add_executable(test_species test_species.cpp)
target_link_libraries(test_species PRIVATE hg_core)
add_test(NAME species COMMAND test_species ${PROJECT_SOURCE_DIR}/examples/params.in
                                           ${PROJECT_SOURCE_DIR}/examples/example_obstacles.obs)

add_executable(test_simulation test_simulation.cpp)
target_link_libraries(test_simulation PRIVATE hg_core)
add_test(NAME simulation COMMAND test_simulation ${PROJECT_SOURCE_DIR}/examples/params.in
                                                 ${PROJECT_SOURCE_DIR}/examples/example_obstacles.obs)

# The executable: --check accepts the canonical parameter file and rejects a malformed one.
add_test(NAME cli_check COMMAND hyperGalton2D --check ${PROJECT_SOURCE_DIR}/examples/params.in)
add_test(NAME cli_check_rejects COMMAND hyperGalton2D --check ${CMAKE_CURRENT_SOURCE_DIR}/data/bad_unknown_key.in)
set_tests_properties(cli_check_rejects PROPERTIES WILL_FAIL TRUE)
add_test(NAME cli_version COMMAND hyperGalton2D --version)
set_tests_properties(cli_version PROPERTIES PASS_REGULAR_EXPRESSION "Box2D 3\\.2\\.0")
add_test(NAME cli_calibrate COMMAND hyperGalton2D --calibrate ${PROJECT_SOURCE_DIR}/examples/params.in)
set_tests_properties(cli_calibrate PROPERTIES PASS_REGULAR_EXPRESSION "e_normal")

add_executable(test_galton_stats test_galton_stats.cpp)
target_link_libraries(test_galton_stats PRIVATE hg_io)
add_test(NAME galton_stats COMMAND test_galton_stats)

# The analysis tool on a real trajectory file (40 grains of the format example), and a corrupted
# copy whose header declares one grain too many.
add_test(NAME cli_galton_stats COMMAND galton_stats --bootstrap 50 --inner 20
                                       ${CMAKE_CURRENT_SOURCE_DIR}/data/trajectories_small.dat)
set_tests_properties(cli_galton_stats PROPERTIES PASS_REGULAR_EXPRESSION "v_y 4-8 [0-9]")
add_test(NAME cli_galton_stats_rejects COMMAND galton_stats ${CMAKE_CURRENT_SOURCE_DIR}/data/bad_trajectories.dat)
set_tests_properties(cli_galton_stats_rejects PROPERTIES WILL_FAIL TRUE)
# A trajectory file written before the t_at_ columns existed is still read (v_y is then nan).
add_test(NAME cli_galton_stats_notimes COMMAND galton_stats --bootstrap 50 --inner 20
                                               ${CMAKE_CURRENT_SOURCE_DIR}/data/trajectories_notimes.dat)
set_tests_properties(cli_galton_stats_notimes PROPERTIES PASS_REGULAR_EXPRESSION "v_y 2-4 nan")

# Trajectory files: round trip of both formats; the columnar copy it leaves is read by galton_stats
# and by the Python reader (scripts/hg_trajectories.py, if Python 3 with numpy is available).
add_executable(test_trajectory_io test_trajectory_io.cpp)
target_link_libraries(test_trajectory_io PRIVATE hg_io)
set(COLUMNAR_SMALL ${CMAKE_CURRENT_BINARY_DIR}/trajectories_small.col)
add_test(NAME trajectory_io COMMAND test_trajectory_io ${CMAKE_CURRENT_SOURCE_DIR}/data/trajectories_small.dat
                                                       ${COLUMNAR_SMALL})
set_tests_properties(trajectory_io PROPERTIES FIXTURES_SETUP columnar_small)
add_test(NAME cli_galton_stats_columnar COMMAND galton_stats --bootstrap 50 --inner 20 ${COLUMNAR_SMALL})
set_tests_properties(cli_galton_stats_columnar PROPERTIES FIXTURES_REQUIRED columnar_small
                                                          PASS_REGULAR_EXPRESSION "v_y 4-8 [0-9]")
# Python tests: the scripts of scripts/ exercised with synthetic inputs and the small test files.
find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
  add_test(NAME hg_trajectories_py
           COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_hg_trajectories.py
                   ${CMAKE_CURRENT_SOURCE_DIR}/data/trajectories_small.dat ${COLUMNAR_SMALL})
  set_tests_properties(hg_trajectories_py PROPERTIES FIXTURES_REQUIRED columnar_small)
  add_test(NAME compare_classes_py
           COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_compare_classes.py ${PROJECT_SOURCE_DIR})
  # Self-tests of the analysis scripts (synthetic data; some read the tables of data/).
  foreach(selftest t1/collapse t2/arrival s1/sieve s1/rescale_arrays)
    string(REPLACE "/" "_" selftest_name ${selftest})
    add_test(NAME ${selftest_name}_py
             COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/scripts/${selftest}.py --selftest)
  endforeach()
  add_test(NAME hgpaths_py COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_hgpaths.py ${PROJECT_SOURCE_DIR})
  add_test(NAME keppler_py COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_keppler.py ${PROJECT_SOURCE_DIR} ${HG_BIN_DIR})
  set_tests_properties(keppler_py PROPERTIES SKIP_RETURN_CODE 77)
  add_test(NAME figures_py COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_figures.py ${PROJECT_SOURCE_DIR})
  set_tests_properties(figures_py PROPERTIES SKIP_RETURN_CODE 77)
  add_test(NAME trap_count_py COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_trap_count.py ${PROJECT_SOURCE_DIR})
  add_test(NAME compare_data_py COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_compare_data.py ${PROJECT_SOURCE_DIR})
  add_test(NAME array_manifest_py COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_array_manifest.py ${PROJECT_SOURCE_DIR})
  add_test(NAME launch_py
           COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_launch.py ${PROJECT_SOURCE_DIR} ${HG_BIN_DIR})
endif()

# Static shapes (hopper, dividers): format, rules, bounce, fill and discharge.
add_executable(test_shapes test_shapes.cpp)
target_link_libraries(test_shapes PRIVATE hg_core)
add_test(NAME shapes COMMAND test_shapes ${PROJECT_SOURCE_DIR}/examples/params.in)

add_executable(test_lattice test_lattice.cpp)
target_link_libraries(test_lattice PRIVATE hg_io)
add_test(NAME lattice COMMAND test_lattice ${PROJECT_SOURCE_DIR}/examples/example_obstacles.obs)

add_executable(test_trap_visits test_trap_visits.cpp)
target_link_libraries(test_trap_visits PRIVATE hg_io)
add_test(NAME trap_visits COMMAND test_trap_visits)

add_executable(test_rsa test_rsa.cpp)
target_link_libraries(test_rsa PRIVATE hg_io)
add_test(NAME rsa COMMAND test_rsa)

# The event-driven model of Bruno et al. (2003); links hg_core only to compare the injection
# sequence with the Box2D injector.
add_executable(test_event_driven test_event_driven.cpp)
target_link_libraries(test_event_driven PRIVATE hg_core)
add_test(NAME event_driven COMMAND test_event_driven ${PROJECT_SOURCE_DIR}/examples/params.in)

# Structural statistics of obstacle patterns (array_stats).
add_executable(test_array_structure test_array_structure.cpp)
target_link_libraries(test_array_structure PRIVATE hg_io)
add_test(NAME array_structure COMMAND test_array_structure)
add_test(NAME cli_array_stats COMMAND array_stats --voids 2000 --windows 200
         ${PROJECT_SOURCE_DIR}/examples/example_obstacles.obs)

# Matched-fluid control (make_fluid).
add_executable(test_matched_fluid test_matched_fluid.cpp)
target_link_libraries(test_matched_fluid PRIVATE hg_io)
add_test(NAME matched_fluid COMMAND test_matched_fluid)
add_executable(test_trap_bias test_trap_bias.cpp)
target_link_libraries(test_trap_bias PRIVATE hg_io)
add_test(NAME trap_bias COMMAND test_trap_bias)
set(FLUID_SMALL ${CMAKE_CURRENT_BINARY_DIR}/fluid_small.obs)
add_test(NAME cli_make_fluid COMMAND make_fluid --reference ${PROJECT_SOURCE_DIR}/examples/example_obstacles.obs
         --rcut 1.5 --iterations 2 --sweeps 20 --samples 5 --final-sweeps 50 --created 2026-11-04 --output ${FLUID_SMALL})
set_tests_properties(cli_make_fluid PROPERTIES FIXTURES_SETUP fluid_small)
add_test(NAME cli_array_stats_fluid COMMAND array_stats --voids 2000 --windows 200 ${FLUID_SMALL})
set_tests_properties(cli_array_stats_fluid PROPERTIES FIXTURES_REQUIRED fluid_small)

# Level B of the reproduction (scripts/reproduce/check_all.sh): small runs per family, regenerated arrangements, tables from tables,
# figures. The quick variant (about 2 minutes) is part of the default run; the full one (about 5 minutes, adds the dense-flow runs)
# is opt-in: cmake -DHG_REPRODUCE_FULL=ON. Both are skipped when hyper2D is not built (scripts/setup_external.sh).
if(Python3_Interpreter_FOUND)
  add_test(NAME reproduce_quick
           COMMAND ${PROJECT_SOURCE_DIR}/scripts/reproduce/check_all.sh --quick --skip-if-no-externals)
  set_tests_properties(reproduce_quick PROPERTIES LABELS reproduce SKIP_RETURN_CODE 77 TIMEOUT 600
                       ENVIRONMENT "HG_BIN=${HG_BIN_DIR}")
  option(HG_REPRODUCE_FULL "Register the full level-B check (scripts/reproduce/check_all.sh) as a test" OFF)
  if(HG_REPRODUCE_FULL)
    add_test(NAME reproduce_full
             COMMAND ${PROJECT_SOURCE_DIR}/scripts/reproduce/check_all.sh --skip-if-no-externals)
    set_tests_properties(reproduce_full PROPERTIES LABELS reproduce-full SKIP_RETURN_CODE 77 TIMEOUT 1200
                         ENVIRONMENT "HG_BIN=${HG_BIN_DIR}")
  endif()
endif()
