cmake_minimum_required(VERSION 3.20)

project(sudoku_dlx VERSION 0.2.3 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

option(SUDOKU_DLX_WERROR "Treat compiler warnings as errors" OFF)
option(SUDOKU_DLX_SANITIZE "Build with AddressSanitizer and UBSan" OFF)

function(enable_project_warnings target)
  if(CMAKE_CXX_COMPILER_ID MATCHES "AppleClang|Clang|GNU")
    target_compile_options(${target} PRIVATE -Wall -Wextra -Wpedantic -Wshadow)
    if(SUDOKU_DLX_WERROR)
      target_compile_options(${target} PRIVATE -Werror)
    endif()
  endif()
endfunction()

if(SUDOKU_DLX_SANITIZE)
  add_compile_options(-fsanitize=address,undefined -fno-omit-frame-pointer)
  add_link_options(-fsanitize=address,undefined)
endif()

# --- Targets ----------------------------------------------------------------

add_library(sudoku_core STATIC
  src/dlx.cpp
  src/sudoku.cpp)
target_include_directories(sudoku_core PUBLIC
  ${CMAKE_CURRENT_SOURCE_DIR}/src)
enable_project_warnings(sudoku_core)

add_executable(solve src/main.cpp)
target_link_libraries(solve PRIVATE sudoku_core)
target_compile_definitions(solve PRIVATE
  SUDOKU_DLX_VERSION="${PROJECT_VERSION}")
enable_project_warnings(solve)

include(GNUInstallDirs)
install(TARGETS solve RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})

# --- Tests ------------------------------------------------------------------

include(CTest)
if(BUILD_TESTING)
  find_package(Catch2 3 QUIET)
  if(NOT Catch2_FOUND)
    include(FetchContent)
    FetchContent_Declare(Catch2
      GIT_REPOSITORY https://github.com/catchorg/Catch2.git
      GIT_TAG v3.8.1)
    FetchContent_MakeAvailable(Catch2)
  endif()

  add_executable(sudoku_tests
    tests/test_dlx.cpp
    tests/test_sudoku.cpp)
  target_link_libraries(sudoku_tests PRIVATE
    sudoku_core Catch2::Catch2WithMain)
  target_compile_definitions(sudoku_tests PRIVATE
    SUDOKU_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
  enable_project_warnings(sudoku_tests)

  include(Catch)
  catch_discover_tests(sudoku_tests)

  add_test(NAME cli_help COMMAND solve --help)
  set_tests_properties(cli_help PROPERTIES
    PASS_REGULAR_EXPRESSION "Usage: ")

  # The exit status is part of the command line contract: a script wrapping
  # the solver tells a bad file from a bad invocation by it.
  add_test(NAME cli_version
    COMMAND ${CMAKE_COMMAND}
      -DSOLVE=$<TARGET_FILE:solve>
      -DARGS=--version
      -DEXPECTED_STATUS=0
      "-DEXPECTED_STDOUT=solve ${PROJECT_VERSION}"
      -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_cli_status.cmake)

  # "-" used to be accepted as an operand and then opened as a file name.
  add_test(NAME cli_dash_is_option
    COMMAND ${CMAKE_COMMAND}
      -DSOLVE=$<TARGET_FILE:solve>
      -DARGS=-
      -DEXPECTED_STATUS=2
      "-DEXPECTED_STDERR=Unknown option: -"
      -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_cli_status.cmake)

  add_test(NAME cli_write_failure
    COMMAND ${CMAKE_COMMAND}
      -DSOLVE=$<TARGET_FILE:solve>
      "-DARGS=${CMAKE_CURRENT_SOURCE_DIR}/r1c.txt;${CMAKE_CURRENT_BINARY_DIR}/no_such_dir/results.txt"
      -DEXPECTED_STATUS=3
      "-DEXPECTED_STDERR=Could not write results"
      -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_cli_status.cmake)

  add_test(NAME cli_unknown_option COMMAND solve --no-such-flag)
  set_tests_properties(cli_unknown_option PROPERTIES WILL_FAIL TRUE)

  add_test(NAME cli_relative_path COMMAND solve r1c.txt)
  set_tests_properties(cli_relative_path PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
    PASS_REGULAR_EXPRESSION "One Hundred One puzzles processed")

  add_test(NAME cli_missing_input COMMAND solve)
  set_tests_properties(cli_missing_input PROPERTIES WILL_FAIL TRUE)

  # Fixture grids, written at configure time so the tests need no data files.
  #
  # An empty grid has 6.67e21 solutions: with --first it yields one, and with a
  # 1 ms limit its search cannot finish.
  set(EMPTY_GRID_FILE ${CMAKE_CURRENT_BINARY_DIR}/empty_grid.txt)
  file(WRITE ${EMPTY_GRID_FILE}
    "000000000000000000000000000000000000000000000000000000000000000000000000000000000\n")

  # A grid that is already complete, so it is its own solution.
  set(SOLVED_GRID_FILE ${CMAKE_CURRENT_BINARY_DIR}/solved_grid.txt)
  file(WRITE ${SOLVED_GRID_FILE}
    "534678912672195348198342567859761423426853791713924856961537284287419635345286179\n")

  # A grid whose clues contradict one another: two 8s in the last row and
  # column.
  set(CONTRADICTORY_GRID_FILE ${CMAKE_CURRENT_BINARY_DIR}/contradictory_grid.txt)
  file(WRITE ${CONTRADICTORY_GRID_FILE}
    "534678912672195348198342567859761423426853791713924856961537284287419635345286178\n")

  add_test(NAME cli_contradictory_clues COMMAND solve ${CONTRADICTORY_GRID_FILE})
  set_tests_properties(cli_contradictory_clues PROPERTIES
    PASS_REGULAR_EXPRESSION "Contradictory clues")

  # A line that is not a puzzle is skipped, not silently ignored: the run
  # reports the line number and exits with status 4.
  set(SKIPPED_LINES_FILE ${CMAKE_CURRENT_BINARY_DIR}/skipped_lines.txt)
  file(WRITE ${SKIPPED_LINES_FILE}
    "530070000600195000098000060800060003400803001700020006060000280000419005000080079\n"
    "not a puzzle\n"
    "530070000600195000098000060800060003400803001700020006060000280000419005000080079\n")
  add_test(NAME cli_skipped_lines
    COMMAND ${CMAKE_COMMAND}
      -DSOLVE=$<TARGET_FILE:solve>
      -DINPUT=${SKIPPED_LINES_FILE}
      -DOUTPUT=${CMAKE_CURRENT_BINARY_DIR}/skipped_lines_results.txt
      -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_skipped_lines.cmake)

  add_test(NAME cli_failed_load_writes_no_file
    COMMAND ${CMAKE_COMMAND}
      -DSOLVE=$<TARGET_FILE:solve>
      -DINPUT=${CMAKE_CURRENT_BINARY_DIR}/no_such_input.txt
      -DOUTPUT=${CMAKE_CURRENT_BINARY_DIR}/failed_load_results.txt
      -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_failed_load.cmake)

  add_test(NAME cli_solved_grid_not_repeated
    COMMAND ${CMAKE_COMMAND}
      -DSOLVE=$<TARGET_FILE:solve>
      -DINPUT=${SOLVED_GRID_FILE}
      -DOUTPUT=${CMAKE_CURRENT_BINARY_DIR}/solved_results.txt
      -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_no_repeated_grid.cmake)

  add_test(NAME cli_first_solution COMMAND solve --first ${EMPTY_GRID_FILE})
  set_tests_properties(cli_first_solution PROPERTIES
    PASS_REGULAR_EXPRESSION "One solution identified")

  add_test(NAME cli_time_limit_zero COMMAND solve --time-limit 0 r1c.txt)
  set_tests_properties(cli_time_limit_zero PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
    PASS_REGULAR_EXPRESSION "One Hundred One puzzles processed")

  add_test(NAME cli_timeout_reported
    COMMAND ${CMAKE_COMMAND}
      -DSOLVE=$<TARGET_FILE:solve>
      -DINPUT=${EMPTY_GRID_FILE}
      -DOUTPUT=${CMAKE_CURRENT_BINARY_DIR}/timeout_results.txt
      -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_timeout.cmake)

  add_test(NAME cli_bad_time_limit COMMAND solve --time-limit soon r1c.txt)
  set_tests_properties(cli_bad_time_limit PROPERTIES WILL_FAIL TRUE)

  add_test(NAME cli_bad_max_solutions COMMAND solve --max-solutions 0 r1c.txt)
  set_tests_properties(cli_bad_max_solutions PROPERTIES WILL_FAIL TRUE)
endif()

# --- Tooling ----------------------------------------------------------------

set(FORMAT_SOURCES
  ${CMAKE_CURRENT_SOURCE_DIR}/src/dlx.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/src/dlx.hpp
  ${CMAKE_CURRENT_SOURCE_DIR}/src/sudoku.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/src/sudoku.hpp
  ${CMAKE_CURRENT_SOURCE_DIR}/src/main.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_dlx.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_sudoku.cpp)

find_program(CLANG_FORMAT_EXE NAMES clang-format
  HINTS /opt/homebrew/opt/llvm/bin)
if(CLANG_FORMAT_EXE)
  add_custom_target(format
    COMMAND ${CLANG_FORMAT_EXE} -i ${FORMAT_SOURCES}
    COMMENT "Formatting C++ sources")
  add_custom_target(format-check
    COMMAND ${CLANG_FORMAT_EXE} --dry-run --Werror ${FORMAT_SOURCES}
    COMMENT "Checking C++ formatting")
endif()

find_program(CLANG_TIDY_EXE NAMES clang-tidy
  HINTS /opt/homebrew/opt/llvm/bin)
if(CLANG_TIDY_EXE)
  add_custom_target(tidy
    COMMAND ${CLANG_TIDY_EXE} -p ${CMAKE_BINARY_DIR} --quiet
      ${CMAKE_CURRENT_SOURCE_DIR}/src/dlx.cpp
      ${CMAKE_CURRENT_SOURCE_DIR}/src/sudoku.cpp
      ${CMAKE_CURRENT_SOURCE_DIR}/src/main.cpp
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
    COMMENT "Running clang-tidy"
    USES_TERMINAL)
endif()
