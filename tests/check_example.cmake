# Runs one example and compares its result with the stored one (an
# ensemble example, with ensemble.toml: its members.csv and, where stored,
# sensitivity.csv and best.csv; synthetic seismic and wells: also the
# stored .sgy and .las files; exports to reservoir and mapping formats:
# the stored .grdecl, .zmap, .cps, .csv and .xyz files; a run with
# [checkpoint]: then restarts from
# each checkpoint it wrote and compares again).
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
foreach(part run.toml ensemble.toml maps curves interpretation)
  if(EXISTS "${SRC}/${ex}/${part}")
    file(COPY "${SRC}/${ex}/${part}" DESTINATION "${WORK}/${ex}")
  endif()
endforeach()

if(EXISTS "${SRC}/${ex}/ensemble.toml")
  set(args --ensemble "${ex}/ensemble.toml")
  set(compare output/ensemble/members.csv)
  foreach(f sensitivity.csv best.csv)
    if(EXISTS "${SRC}/${ex}/output/ensemble/${f}")
      list(APPEND compare output/ensemble/${f})
    endif()
  endforeach()
else()
  set(args "${ex}/run.toml")
  set(compare output/result.gridb)
  file(GLOB synthetics RELATIVE "${SRC}/${ex}"
    "${SRC}/${ex}/output/*.sgy" "${SRC}/${ex}/output/*.las")
  list(SORT synthetics)
  list(APPEND compare ${synthetics})
  file(GLOB_RECURSE exports RELATIVE "${SRC}/${ex}"
    "${SRC}/${ex}/output/*.grdecl" "${SRC}/${ex}/output/*.zmap"
    "${SRC}/${ex}/output/*.cps" "${SRC}/${ex}/output/*.csv"
    "${SRC}/${ex}/output/*.xyz")
  list(SORT exports)
  list(APPEND compare ${exports})
endif()

execute_process(COMMAND "${STDSA}" ${args}
  WORKING_DIRECTORY "${WORK}" RESULT_VARIABLE r
  OUTPUT_FILE "${WORK}/${ex}/output/run.log"
  ERROR_FILE "${WORK}/${ex}/output/run.log")
if(NOT r EQUAL 0)
  message(FATAL_ERROR "${NAME}: STDSA failed (${r}), see ${WORK}/${ex}/output/run.log")
endif()

foreach(f IN LISTS compare)
  execute_process(COMMAND ${CMAKE_COMMAND} -E compare_files
    "${SRC}/${ex}/${f}" "${WORK}/${ex}/${f}"
    RESULT_VARIABLE r)
  if(NOT r EQUAL 0)
    message(FATAL_ERROR "${NAME}: ${f} differs from examples/${NAME}/${f}")
  endif()
endforeach()
# Restarts from each checkpoint must give the same result
set(restarts 0)
if(EXISTS "${SRC}/${ex}/run.toml")
  file(STRINGS "${SRC}/${ex}/run.toml" ckpt_table REGEX "^\\[checkpoint\\]")
  if(ckpt_table)
    file(GLOB ckpts "${WORK}/${ex}/output/*.ckpt")
    list(SORT ckpts)
    if(NOT ckpts)
      message(FATAL_ERROR "${NAME}: [checkpoint] but no checkpoint written")
    endif()
    foreach(c IN LISTS ckpts)
      get_filename_component(cname "${c}" NAME)
      execute_process(COMMAND "${STDSA}" --restart "${c}" ${args}
        WORKING_DIRECTORY "${WORK}" RESULT_VARIABLE r
        OUTPUT_FILE "${WORK}/${ex}/output/restart.log"
        ERROR_FILE "${WORK}/${ex}/output/restart.log")
      if(NOT r EQUAL 0)
        message(FATAL_ERROR "${NAME}: restart from ${cname} failed (${r}), see ${WORK}/${ex}/output/restart.log")
      endif()
      foreach(f IN LISTS compare)
        execute_process(COMMAND ${CMAKE_COMMAND} -E compare_files
          "${SRC}/${ex}/${f}" "${WORK}/${ex}/${f}"
          RESULT_VARIABLE r)
        if(NOT r EQUAL 0)
          message(FATAL_ERROR "${NAME}: after a restart from ${cname}, ${f} differs from examples/${NAME}/${f}")
        endif()
      endforeach()
      math(EXPR restarts "${restarts} + 1")
    endforeach()
  endif()
endif()
if(restarts GREATER 0)
  message("${NAME}: result identical, also after ${restarts} restarts")
else()
  message("${NAME}: result identical")
endif()
