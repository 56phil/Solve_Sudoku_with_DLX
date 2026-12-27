# DLX Sudoku Solver

[![ci](https://github.com/56phil/Solve_Sudoku_with_DLX/actions/workflows/ci.yml/badge.svg)](https://github.com/56phil/Solve_Sudoku_with_DLX/actions/workflows/ci.yml)

## Table of Contents

- [Description](#description)
- [Requirements](#requirements)
- [Build and run](#build-and-run)
- [Tests](#tests)
- [Tooling](#tooling)
- [Continuous integration](#continuous-integration)
- [Project layout](#project-layout)
- [Changelog](#changelog)
- [Contributing](#contributing)
- [License](#license)
- [Acknowledgements](#acknowledgements)

## Description

This is a C++ implementation of Donald Knuth's Algorithm DLX which enumerates
all solutions to an exact cover problem. It is used to solve Sudoku puzzles.

Puzzles are read from a data file, one 81-digit line each (`0` marks a blank
cell). A 163-character `puzzle,solution` line is also accepted; only the puzzle
is used. Every solution is written to STDOUT and, when an output file is named,
to that file. Error messages go to STDERR.

The puzzle data files are external to this repository; the tracked `r1c.txt` and
`r5M.txt` can be passed directly. Paths are used as given: a relative input name
resolves from the current working directory, an absolute one as-is. An input
file is required.

Each line must be an 81-digit puzzle or a 163-character `puzzle,solution` pair.
Any other line is skipped: its line number goes to STDERR (the first ten of
them, then a count of the rest) and the run exits with status 4, so a truncated
or corrupt data file cannot pass for a clean one.

The exit status says what stopped a run: 0 success, 1 the input file could not
be opened, 2 the command line was wrong, 3 the results file could not be
written, 4 lines of the input were skipped. A results file that cannot be
written is reported ahead of skipped input lines.

The 729-row exact-cover matrix is built once per process and reused for every
puzzle. Puzzles whose clues contradict one another (a value repeated in a row,
column or box) have no solution: they are reported with zero solutions instead
of being searched.

The search for each puzzle is bounded by `--time-limit <ms>` (2.5 seconds by
default, `0` for no limit) and `--max-solutions <n>` (every solution by default;
`--first` means n = 1). A puzzle the time limit cut off is followed by the
marker line `# time limit exceeded` and counted in the summary, so a puzzle with
no solution never looks like one the solver gave up on. A puzzle that arrives
already complete is written once: it is its own solution.

Grids are labelled on the terminal: `puzzle:` for the input line and
`solution <n>:` for each answer, so a complete grid read back from an old
results file cannot pass for one of ours. A grid whose clues contradict one
another is rejected with `Contradictory clues: no solution.` on STDERR and the
marker line `# contradictory clues` in the results file.

## Requirements

- CMake 3.20 or newer
- A C++17 compiler (Clang or GCC)
- Ninja (for the provided presets)
- Catch2 v3 is optional: when it is not installed, CMake fetches v3.8.1
- clang-format 23 and clang-tidy for the `format-check` and `tidy` targets

## Build and run

```sh
cmake --preset release
cmake --build --preset release
./build/release/solve [--time-limit ms] [--max-solutions n | --first] \
                      input_file [output_file]
```

The `debug`, `release`, `asan` (AddressSanitizer + UBSan) and `ci` (release with
warnings as errors) presets are defined in `CMakePresets.json`. `--help` prints
the command line usage and `--version` prints the version.

## Tests

```sh
ctest --preset debug
```

The test binary `sudoku_tests` covers the exact-cover solver on small
constructed matrices, puzzle parsing and formatting helpers, solution counts for
a uniquely solvable puzzle and a two-solution puzzle, the per-puzzle solution
limit, rejection of puzzles whose clues contradict one another, the line numbers
the loader reports for skipped lines, and the results file: both markers and a
solved grid written once. One case solves the whole tracked `r5M.txt`: every one
of its 7,463 puzzles has exactly one solution, and that solution keeps every
clue.

Sixteen further ctest cases drive the `solve` binary itself: `--help`,
`--version`, an unknown option, a lone `-` treated as an option, a relative input
path, a missing input file — with and without an output file, which must then
stay unwritten — a results file that cannot be written, a line that is not a
puzzle, `--first`, `--time-limit 0`, a reported timeout, contradictory clues, a
solved grid written once, and rejection of a bad `--time-limit` and a bad
`--max-solutions`. The failure cases check the exit status: 1 for an input file
that cannot be opened, 2 for a bad command line, 3 for a results file that
cannot be written, 4 for a skipped input line.

## Tooling

```sh
cmake --build --preset debug --target format        # apply clang-format
cmake --build --preset debug --target format-check  # verify formatting
cmake --build --preset debug --target tidy          # run clang-tidy
```

## Continuous integration

`.github/workflows/ci.yml` runs three jobs on `ubuntu-latest`: a `clang++`
release build with `ctest`, formatting and clang-tidy; a `g++` release build
with `ctest`; and an AddressSanitizer + UBSan build with `ctest`.

## Project layout

```
src/dlx.hpp, src/dlx.cpp        Generic Algorithm X (dancing links) solver
src/sudoku.hpp, src/sudoku.cpp  Sudoku model: cached matrix, clue checks, I/O
src/main.cpp                    Command line front end
tests/test_dlx.cpp              Exact-cover solver tests
tests/test_sudoku.cpp           Sudoku, parsing, formatting and I/O tests
tests/check_timeout.cmake       CTest driver for the timeout marker and summary
tests/check_failed_load.cmake   CTest driver for a failed load
tests/check_no_repeated_grid.cmake  CTest driver for a solved input grid
tests/check_skipped_lines.cmake     CTest driver for a skipped input line
tests/check_cli_status.cmake        CTest driver for the exit status contract
r1c.txt, r5M.txt                Tracked puzzle corpora
CHANGELOG.md                    Release notes
CMakeLists.txt, CMakePresets.json
.clang-format, .clang-tidy, .editorconfig
.github/workflows/ci.yml        Continuous integration
.claude/                        Git guardrail hooks
```

## Changelog

Release notes live in [CHANGELOG.md](CHANGELOG.md); the tagged releases are on
[GitHub](https://github.com/56phil/Solve_Sudoku_with_DLX/releases).

## Contributing

Send me a pull request. I ask that you please reach out first. Thank you.

Every change reaches `main` through a pull request and is squash-merged: `main`
is protected and requires the `clang`, `gcc` and `sanitizers` checks to pass.
Release commits take the same path — bump the version in `CMakeLists.txt`, add a
dated `CHANGELOG.md` section, merge — and only then is the merge commit tagged
`vX.Y.Z` and published as a GitHub release built from that section.

## License

### Creative Commons Zero v1.0 Universal

The Creative Commons CC0 Public Domain Dedication waives copyright interest in a
work you've created and dedicates it to the world-wide public domain. Use CC0 to
opt out of copyright entirely and ensure it has the widest reach. As with the
Unlicense and typical software licenses, CC0 disclaims warranties. CC0 is very
similar to the Unlicense.

## Acknowledgements

* [Karl Hajal's DLX Sudoku solver](https://github.com/KarlHajal/DLX-Sudoku-Solver)
  (2017), of which this project began as a fork: the solver here descends from
  that implementation.
* Dr Knuth's *Dancing Links* Paper: http://www.ocf.berkeley.edu/~jchu/publicportal/sudoku/0011047.pdf
* Jonathan Chu's detailed explanation on turning a Sudoku grid into an exact cover problem: https://www.ocf.berkeley.edu/~jchu/publicportal/sudoku/sudoku.paper.html
