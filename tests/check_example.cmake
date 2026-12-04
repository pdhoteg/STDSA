# Runs one example and compares its result with the stored one.
# Used by ctest (see CMakeLists.txt); can also be run by hand:
#
#   cmake -DSRC=<project> -DWORK=<work dir> -DSTDSA=<STDSA program> \
#     -DNAME=<example folder> -P tests/check_example.cmake

cmake_minimum_required(VERSION 3.20)

foreach(v SRC WORK STDSA NAME)
  if(NOT ${v})
    message(FATAL_ERROR "${v} must be given")
  endif()
endforeach()

set(ex "examples/${NAME}")
file(REMOVE_RECURSE "${WORK}/${ex}")
file(MAKE_DIRECTORY "${WORK}/${ex}/output")
foreach(part run.toml maps curves)
  if(EXISTS "${SRC}/${ex}/${part}")
    file(COPY "${SRC}/${ex}/${part}" DESTINATION "${WORK}/${ex}")
  endif()
endforeach()

execute_process(COMMAND "${STDSA}" "${ex}/run.toml"
  WORKING_DIRECTORY "${WORK}" RESULT_VARIABLE r
  OUTPUT_FILE "${WORK}/${ex}/output/run.log"
  ERROR_FILE "${WORK}/${ex}/output/run.log")
if(NOT r EQUAL 0)
  message(FATAL_ERROR "${NAME}: STDSA failed (${r}), see ${WORK}/${ex}/output/run.log")
endif()

execute_process(COMMAND ${CMAKE_COMMAND} -E compare_files
  "${SRC}/${ex}/output/result.gridb" "${WORK}/${ex}/output/result.gridb"
  RESULT_VARIABLE r)
if(NOT r EQUAL 0)
  message(FATAL_ERROR "${NAME}: result differs from examples/${NAME}/output/result.gridb")
endif()
message("${NAME}: result identical")
