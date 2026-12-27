# Runs the solver on a file with a line that is not a puzzle and checks that the
# line is reported by number, that the run exits with status 4, and that the
# results file holds the two real puzzles only.
#
# Required: SOLVE (binary), INPUT (puzzle file), OUTPUT (results file).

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
  ERROR_VARIABLE stderr_text)

if(NOT exit_code EQUAL 4)
  message(FATAL_ERROR "solve exited with status ${exit_code}, expected 4")
endif()

if(NOT stderr_text MATCHES "Line 2 is not a puzzle")
  message(FATAL_ERROR "no report of line 2 in: ${stderr_text}")
endif()

file(STRINGS "${OUTPUT}" lines)
list(LENGTH lines line_count)
if(NOT line_count EQUAL 4)
  message(FATAL_ERROR
    "expected two puzzles and two solutions, found ${line_count} line(s)")
endif()
