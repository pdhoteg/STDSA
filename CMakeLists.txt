# STDSA (Syn-Tectonic Deformation and Sedimentation Architecture):
# sedimentary and stratigraphic forward modeling
#
# Targets:
#   stdsa_core  static library (src/core, io, model, processes)
#   STDSA       simulation program (src/app)
#   tests       one test per example (ctest)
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
# of the time goes into steps that must run in order (the channel profile,
# the rounds of dispersion one after the other); the PSPI depth migration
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
  src/core/*.cxx src/io/*.cxx src/model/*.cxx src/processes/*.cxx)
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
