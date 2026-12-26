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

if(exit_code EQUAL 0)
  message(FATAL_ERROR "solve succeeded on a missing input file")
endif()

if(EXISTS "${OUTPUT}")
  message(FATAL_ERROR "solve wrote ${OUTPUT} for a missing input file")
endif()
