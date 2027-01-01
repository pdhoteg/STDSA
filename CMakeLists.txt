# STDSA (Syn-Tectonic Deformation and Sedimentation Architecture):
# sedimentary and stratigraphic forward modeling
#
# Targets:
#   stdsa_core  static library (src/core, io, model, processes)
#   STDSA       simulation program (src/app)
#   tests       one test per example and the unit tests (ctest)
#
# Armadillo: headers are found in $ARMADILLO_ROOT/include or the usual
# places; the Armadillo library (or OpenBLAS on MSVC) is linked if found.
#
#   cmake -S . -B build && cmake --build build
cmake_minimum_required(VERSION 3.20)
project(STDSA LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release)
endif()

set(STDSA_VERSION "1.0")

# Results must not depend on fused multiply-add
if(NOT MSVC)
  add_compile_options(-ffp-contract=off)
  # Loops over independent values may work on several at once (core/row_loop.h)
  add_compile_options(-fopenmp-simd)
  add_compile_definitions(STDSA_ROW_LOOPS)
endif()

find_path(ARMADILLO_INCLUDE_DIR armadillo
  HINTS $ENV{ARMADILLO_ROOT}/include /opt/homebrew/opt/armadillo/include)
find_library(ARMADILLO_LIBRARY armadillo
  HINTS $ENV{ARMADILLO_ROOT}/lib /opt/homebrew/opt/armadillo/lib)
if(NOT ARMADILLO_INCLUDE_DIR)
  message(FATAL_ERROR "Armadillo headers not found: set ARMADILLO_ROOT")
endif()

set(STDSA_EXTRA_LIBS "")
if(MSVC)
  set(STDSA_EXTRA_LIBS
    $ENV{ARMADILLO_ROOT}/examples/lib_win64/libopenblas.lib)
  # setargv.obj expands wildcards on the command line (STDSA input\*.toml)
  file(TO_CMAKE_PATH
    "$ENV{VCToolsInstallDir}lib\\x64\\setargv.obj" STDSA_SETARGV)
elseif(ARMADILLO_LIBRARY)
  set(STDSA_EXTRA_LIBS ${ARMADILLO_LIBRARY})
endif()

# OpenMP (off by default): the erosion of each dispersion round and the
# compaction of the columns run on several cores, with the same result
# bytes as on one; the number of threads is OMP_NUM_THREADS. On the
# example grids, and on a grid of 640 x 400 nodes, it is not faster: most
# of the time goes into steps that must run in order (the
# rounds of dispersion, one after the other); the PSPI depth migration
# of [[seismic]] does gain (its frequencies run in parallel). Ensembles
# run their members in parallel processes instead
option(STDSA_OPENMP "Run independent grid loops in parallel (OpenMP)" OFF)
if(STDSA_OPENMP)
  if(APPLE AND NOT OpenMP_ROOT AND EXISTS /opt/homebrew/opt/libomp)
    set(OpenMP_ROOT /opt/homebrew/opt/libomp)
  endif()
  find_package(OpenMP COMPONENTS CXX)
  if(OpenMP_CXX_FOUND)
    list(APPEND STDSA_EXTRA_LIBS OpenMP::OpenMP_CXX)
  else()
    message(STATUS "OpenMP not found: STDSA runs on one core")
  endif()
endif()

############################ Simulation library ############################

file(GLOB STDSA_CORE_SOURCES CONFIGURE_DEPENDS
  src/core/*.cxx src/io/*.cxx src/model/*.cxx src/model/links/*.cxx
  src/processes/*.cxx)
add_library(stdsa_core STATIC ${STDSA_CORE_SOURCES})
target_include_directories(stdsa_core PUBLIC src ${ARMADILLO_INCLUDE_DIR})
target_link_libraries(stdsa_core PUBLIC ${STDSA_EXTRA_LIBS})

############################ STDSA program ##############################

configure_file(src/app/stdsa_config.h.in
  ${PROJECT_BINARY_DIR}/stdsa_config.h)
add_executable(STDSA src/app/main.cxx ${STDSA_SETARGV})
target_include_directories(STDSA PRIVATE ${PROJECT_BINARY_DIR})
target_link_libraries(STDSA PRIVATE stdsa_core)

############################ Checks (ctest) ################################

# Run every example and compare its result with examples/<name>/output:
#   ctest --test-dir build -C Release -j 8 --output-on-failure
enable_testing()
file(GLOB STDSA_EXAMPLES RELATIVE ${PROJECT_SOURCE_DIR}/examples
  ${PROJECT_SOURCE_DIR}/examples/[0-9]*)
foreach(name IN LISTS STDSA_EXAMPLES)
  add_test(NAME ${name}
    COMMAND ${CMAKE_COMMAND} -DSRC=${PROJECT_SOURCE_DIR}
      -DWORK=${PROJECT_BINARY_DIR}/check -DSTDSA=$<TARGET_FILE:STDSA>
      -DNAME=${name} -P ${PROJECT_SOURCE_DIR}/tests/check_example.cmake)
  set_tests_properties(${name} PROPERTIES TIMEOUT 3600)
endforeach()

# Unit tests of the curves, grid tools, grid files and sediment layers:
#   ctest --test-dir build -C Release -j 8 -R unit_
option(STDSA_UNIT_TESTS "Build the unit tests" ON)
if(STDSA_UNIT_TESTS)
  foreach(part piecewise_curve grid_sampling grid_checks number_format
               grid_file grid_damage grid_examples)
    add_executable(test_${part} tests/unit/test_${part}.cxx)
    target_link_libraries(test_${part} PRIVATE stdsa_core)
  endforeach()
  foreach(part piecewise_curve grid_sampling grid_checks number_format
               grid_file)
    add_test(NAME unit_${part} COMMAND test_${part})
  endforeach()
  # The time of the curves is compared, so nothing else may run beside it
  set_tests_properties(unit_piecewise_curve PROPERTIES RUN_SERIAL TRUE)

  # Sediment layers and the exchange of grains with the bed
  find_package(Threads REQUIRED)
  foreach(part bed_exchange layers random slope storage threads)
    add_executable(test_${part} tests/unit/test_${part}.cxx)
    target_link_libraries(test_${part} PRIVATE stdsa_core Threads::Threads)
  endforeach()
  foreach(part bed_exchange layers storage threads)
    add_test(NAME unit_${part} COMMAND test_${part})
  endforeach()
  foreach(part time cells)
    add_test(NAME unit_slope_${part} COMMAND test_slope ${part})
  endforeach()
  # Grain sizes in flow over land; positions of the nodes on the map
  foreach(part flow_mobility node_positions)
    add_executable(test_${part} tests/unit/test_${part}.cxx)
    target_link_libraries(test_${part} PRIVATE stdsa_core)
    add_test(NAME unit_${part} COMMAND test_${part})
  endforeach()
  # Slope dispersion: diffusion of the deposits
  foreach(part bed_diffusion slope_dispersion)
    add_executable(test_${part} tests/unit/test_${part}.cxx)
    target_link_libraries(test_${part} PRIVATE stdsa_core Threads::Threads)
  endforeach()
  foreach(case cosine step extremes passive sorting rock timespace carried guess
      threads bound)
    add_test(NAME unit_diffusion_${case} COMMAND test_bed_diffusion ${case})
  endforeach()
  foreach(part still falling)
    add_test(NAME unit_diffusion_shelf_${part}
      COMMAND test_bed_diffusion shelf ${part})
  endforeach()
  foreach(part 0 1 2 3)
    add_test(NAME unit_diffusion_volume_${part}
      COMMAND test_bed_diffusion volume ${part})
  endforeach()
  foreach(case values settings)
    add_test(NAME unit_slope_dispersion_${case}
      COMMAND test_slope_dispersion ${case})
  endforeach()
  # Processes against exact solutions, and whole runs of small run files
  foreach(part processes runs)
    add_executable(test_${part} tests/unit/test_${part}.cxx)
    target_link_libraries(test_${part} PRIVATE stdsa_core)
  endforeach()
  foreach(case burial step_means stream_power covered_rock rock_looked_up
      carbon faults gaps cement
      folded_rock latest_reflection tidal_currents tidal_bed)
    add_test(NAME unit_processes_${case} COMMAND test_processes ${case})
  endforeach()
  foreach(case sea_level tectonics_kept weight shallow_waves refused
      failed_files clear_water growth_settings)
    add_test(NAME unit_runs_${case} COMMAND test_runs ${case})
  endforeach()
  # Waves: wave field, wave transport, longshore current, settings
  function(stdsa_wave_test name)
    add_executable(${name} tests/unit/${name}.cxx)
    target_link_libraries(${name} PRIVATE stdsa_core Threads::Threads)
    target_compile_definitions(${name} PRIVATE
      STDSA_TEST_DATA="${PROJECT_SOURCE_DIR}/tests/data")
    foreach(case ${ARGN})
      add_test(NAME unit_${name}_${case} COMMAND ${name} ${case})
    endforeach()
  endfunction()
  stdsa_wave_test(wave_field_test dispersion plane_beach symmetry breaking
    surf_zone friction energy_budget land)
  stdsa_wave_test(wave_transport_test reef settling bailard no_building
    volumes)
  stdsa_wave_test(longshore_current_test current_plane current_normal
    current_thin)
  stdsa_wave_test(wave_threads_test threads)
  stdsa_wave_test(wave_settings_test settings)
  stdsa_wave_test(wave_direction_test plane_beds plane_edges edge_mirror one_bump
    island rough_ramp shared threads speed)
  stdsa_wave_test(wave_addendum_test bump coast_current tables wave_tolerance)
  # Sand and gravel along the coast
  stdsa_wave_test(drift_law_test worked_example breaking table steepest
    refused)
  stdsa_wave_test(coast_line_test place sides smoothing open_sea saddle lee
    strips)
  stdsa_wave_test(longshore_drift_test straight_0 straight_20 straight_45
    losses_0 losses_20 losses_45 straight_steep bump_100 bump_50 groyne
    groyne_20_years groyne_20_years_50 island volume rock mud mud_place
    mud_full mud_no_room mud_order mirror_mud sorting sources
    mirror_straight mirror_bump restart kept_waiting default_depth refused
    threads balance_off balance_loss balance_gain balance_loss_high
    balance_gain_high balance_bump balance_straight_0 balance_straight_20
    balance_straight_45 balance_losses_0 balance_losses_20 balance_losses_45
    balance_lagoon balance_island balance_sizes balance_mud balance_rock
    balance_passes balance_mirror balance_threads balance_refused)
  stdsa_wave_test(overwash_test amount amount_shared limit flat_bed still_100
    still_50 still_25 rising_100 rising_50 without_overwash last_land
    even_edges lee_edges lagoon_edges lagoon_oblique lee_turned shore_places
    moves_100 moves_50 moves_25 drift_moves_100 drift_moves_50 drift_moves_25
    drift_moves_sides_100 drift_moves_sides_50 drift_moves_sides_25 no_bar
    lagoon_side lee exposure diagonal classes rock volume symmetry threads
    refused)
  # Mud that waves do not let rest
  stdsa_wave_test(wave_mud_test stress coasts_law coasts_runs mud_supply
    spreading edges film solver filling sandy_bed firm_bed start_layers
    closed_lake shelter volumes mirror_turn repeat threads refused)
  stdsa_wave_test(coast_corner_test four_directions set_100 set_fifth set_50
    set_single set_single_fifth long_600 long_1000 single_50 waiting threads)
  # These run up to 8 beds side by side
  foreach(case set_100 set_fifth set_50 set_single set_single_fifth long_600
      long_1000)
    set_tests_properties(unit_coast_corner_test_${case} PROPERTIES
      PROCESSORS 8)
  endforeach()
  # Rivers and lakes
  stdsa_wave_test(river_channel_test sand_size gravel_size transport_law
    refusals)
  stdsa_wave_test(drainage_test surfaces updates lake)
  stdsa_wave_test(river_bed_test steady filling rock)
  stdsa_wave_test(rivers_test delta delta_steps delta_cells turned_coast
    sea_level sea_waves open_edge filled_box lake two_rivers sorting
    odd_cases supply restart threads settings)
  # Growth in place, clear water and vertical motion
  stdsa_wave_test(growth_laws_test light transfer settings)
  stdsa_wave_test(vertical_motion_test exact refusals)
  stdsa_wave_test(column_growth_test reef_at_the_sea last_metre from_20_m
    keeps_up drowns subsidence motion_after several_groups jumps
    varied_curves one_or_many random)
  stdsa_wave_test(in_place_growth_test balance threads refusals share speed)
  stdsa_wave_test(water_clarity_test strip shore source threads)
  # Time steps, links to the processes, volume balance and whole runs
  foreach(name balance_test continue_test crust_test links_test measures_test
      restart_test stop_test tables_test
      run_loop_test run_test settings_test speed_test start_test
      step_plan_test threads_test overwash_run_test start_layer_run_test
      wave_mud_run_test)
    add_executable(${name} tests/unit/${name}.cxx)
    target_include_directories(${name} PRIVATE ${PROJECT_SOURCE_DIR})
    target_link_libraries(${name} PRIVATE stdsa_core Threads::Threads)
  endforeach()
  foreach(name continue_test crust_test links_test
      run_loop_test run_test stop_test tables_test
      settings_test speed_test start_test step_plan_test threads_test)
    add_test(NAME unit_${name} COMMAND ${name})
  endforeach()
  add_test(NAME unit_measures_test COMMAND measures_test $<TARGET_FILE:STDSA>)
  foreach(part land coast deep growth)
    add_test(NAME unit_balance_test_${part} COMMAND balance_test ${part})
  endforeach()
  foreach(part 1 2 3)
    add_test(NAME unit_restart_test_${part} COMMAND restart_test ${part})
  endforeach()
  foreach(part washes restarts settings)
    add_test(NAME unit_overwash_run_test_${part}
      COMMAND overwash_run_test ${part})
  endforeach()
  foreach(part moves restarts start_layers settings)
    add_test(NAME unit_wave_mud_run_test_${part}
      COMMAND wave_mud_run_test ${part})
  endforeach()
  foreach(part written restarts parts balance settings)
    add_test(NAME unit_start_layer_run_test_${part}
      COMMAND start_layer_run_test ${part})
  endforeach()
  # It measures time, so nothing else runs beside it
  set_tests_properties(unit_speed_test PROPERTIES RUN_SERIAL TRUE)
  # Turbidity currents
  stdsa_wave_test(test_turbidity_laws erosion_and_settling mixing source
    mixtures)
  stdsa_wave_test(test_turbidity_flow still_layer dam_break
    steady_with_grains steady_without_grains closed_box round_spreading
    edges)
  stdsa_wave_test(test_turbidity_currents exchange_with_strata fan
    fan_active_layer fan_turned fan_cells fan_events_together
    exchange_every gullies ground_that_holds land supplies split_into_origins events threads)
  stdsa_wave_test(test_rock_apart same_without_speed bare_or_covered
    sand_on_firm_rock mud_on_loose_rock one_part_moves limits)
  stdsa_wave_test(test_loose_mud goes_with_sand sand_alone keeps_its_mud gully
    gully_muddy_current gully_loose_deposits gully_above_rock)
  stdsa_wave_test(test_turbidity_settings accepted refused refused_by_run
    time_curve)
  stdsa_wave_test(shoreface_test natural_beach grain_size sorting at_rest
    reference direction volume threads)
  stdsa_wave_test(shoreface_bed_test bed_05 bed_07 bed_20 bed_22 bed_57 bed_49
    bed_sources bed_layers bed_threads)
  foreach(types RANGE 1 6) # Together over 1 million random operations
    add_test(NAME unit_layers_random_${types} COMMAND
      test_random ${types} 170000)
  endforeach()

  # The grid checks again, compiled as if NaN and infinity did not exist
  if(NOT MSVC)
    add_library(fast_checks STATIC src/core/grid_checks.cxx)
    target_include_directories(fast_checks PUBLIC src
      ${ARMADILLO_INCLUDE_DIR})
    target_compile_options(fast_checks PRIVATE -O3 -ffast-math
      -Wno-nan-infinity-disabled)
    target_compile_definitions(fast_checks PUBLIC ARMA_DONT_USE_WRAPPER
      PRIVATE ARMA_DONT_PRINT_FAST_MATH_WARNING)
    add_executable(test_grid_checks_fast tests/unit/test_grid_checks.cxx)
    target_link_libraries(test_grid_checks_fast PRIVATE fast_checks)
    add_test(NAME unit_grid_checks_fast COMMAND test_grid_checks_fast)
  endif()

  # Long tests are split, so that the parts run side by side
  add_test(NAME unit_example_maps COMMAND
    test_grid_examples maps ${PROJECT_SOURCE_DIR}/examples)
  foreach(part RANGE 7)
    add_test(NAME unit_example_results_${part} COMMAND
      test_grid_examples results ${PROJECT_SOURCE_DIR}/examples ${part} 8)
  endforeach()
  foreach(form grid gridb gridb64)
    add_test(NAME unit_cuts_${form} COMMAND test_grid_damage cuts .${form})
    foreach(seed RANGE 1 8)
      add_test(NAME unit_random_${form}_${seed} COMMAND
        test_grid_damage random .${form} 12500 ${seed})
    endforeach()
  endforeach()

  # Time and memory of the grid files, run by hand
  add_executable(measure_grid_file EXCLUDE_FROM_ALL
    tests/unit/measure_grid_file.cxx)
  target_link_libraries(measure_grid_file PRIVATE stdsa_core)
endif()
