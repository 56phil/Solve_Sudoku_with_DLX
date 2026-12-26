# Runs the solver on one grid with a 1 ms limit and checks that the results file
# carries the timeout marker while the summary counts the cut-off puzzle.
# Running this through cmake keeps the (large) solution output out of the ctest
# log.
#
# Required: SOLVE (binary), INPUT (puzzle file), OUTPUT (results file).

foreach(variable SOLVE INPUT OUTPUT)
  if(NOT DEFINED ${variable})
    message(FATAL_ERROR "${variable} must be set")
  endif()
endforeach()

set(stdout_file "${OUTPUT}.stdout")

execute_process(
  COMMAND "${SOLVE}" --time-limit 1 "${INPUT}" "${OUTPUT}"
  RESULT_VARIABLE exit_code
  OUTPUT_FILE "${stdout_file}"
  ERROR_QUIET)
if(NOT exit_code EQUAL 0)
  message(FATAL_ERROR "solve exited with status ${exit_code}")
endif()

file(STRINGS "${OUTPUT}" marker REGEX "^# time limit exceeded$")
if(NOT marker)
  message(FATAL_ERROR "no timeout marker in ${OUTPUT}")
endif()

file(STRINGS "${stdout_file}" summary REGEX "hit the time limit")
if(NOT summary)
  message(FATAL_ERROR "the summary does not count the timed out puzzle")
endif()
