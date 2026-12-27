# Runs the solver with an input file that does not exist and checks that it
# fails without creating the named results file: an empty results file would
# look like a corpus with no solutions.
#
# Required: SOLVE (binary), INPUT (a path that does not exist), OUTPUT.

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

if(NOT exit_code EQUAL 1)
  message(FATAL_ERROR
    "solve exited with status ${exit_code} on a missing input file, expected 1")
endif()

if(EXISTS "${OUTPUT}")
  message(FATAL_ERROR "solve wrote ${OUTPUT} for a missing input file")
endif()
