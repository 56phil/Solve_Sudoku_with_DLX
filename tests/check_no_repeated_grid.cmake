# Runs the solver on a grid that is already complete and checks that the results
# file holds it once: a complete grid is its own solution, so there is no second
# copy to write.
#
# Required: SOLVE (binary), INPUT (solved grid file), OUTPUT (results file).

foreach(variable SOLVE INPUT OUTPUT)
  if(NOT DEFINED ${variable})
    message(FATAL_ERROR "${variable} must be set")
  endif()
endforeach()

file(REMOVE "${OUTPUT}")

execute_process(
  COMMAND "${SOLVE}" "${INPUT}" "${OUTPUT}"
  RESULT_VARIABLE exit_code
  OUTPUT_QUIET
  ERROR_QUIET)
if(NOT exit_code EQUAL 0)
  message(FATAL_ERROR "solve exited with status ${exit_code}")
endif()

file(STRINGS "${OUTPUT}" lines)
list(LENGTH lines line_count)
if(NOT line_count EQUAL 1)
  message(FATAL_ERROR
    "expected the grid once, found ${line_count} line(s) in ${OUTPUT}")
endif()
