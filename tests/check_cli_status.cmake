# Runs the solver and checks the command line contract: the exit status, and
# the text it prints on stdout or stderr. The output is captured rather than
# logged, because a run over a puzzle file prints megabytes of grids.
#
# Required: SOLVE (binary), ARGS (list of arguments), EXPECTED_STATUS.
# Optional: EXPECTED_STDOUT, EXPECTED_STDERR (regular expressions).

foreach(variable SOLVE ARGS EXPECTED_STATUS)
  if(NOT DEFINED ${variable})
    message(FATAL_ERROR "${variable} must be set")
  endif()
endforeach()

execute_process(
  COMMAND "${SOLVE}" ${ARGS}
  RESULT_VARIABLE exit_code
  OUTPUT_VARIABLE stdout_text
  ERROR_VARIABLE stderr_text)

if(NOT exit_code EQUAL EXPECTED_STATUS)
  message(FATAL_ERROR
    "solve ${ARGS} exited with status ${exit_code}, expected ${EXPECTED_STATUS}")
endif()

if(DEFINED EXPECTED_STDOUT AND NOT (stdout_text MATCHES "${EXPECTED_STDOUT}"))
  message(FATAL_ERROR
    "stdout does not match \"${EXPECTED_STDOUT}\": ${stdout_text}")
endif()

if(DEFINED EXPECTED_STDERR AND NOT (stderr_text MATCHES "${EXPECTED_STDERR}"))
  message(FATAL_ERROR
    "stderr does not match \"${EXPECTED_STDERR}\": ${stderr_text}")
endif()
