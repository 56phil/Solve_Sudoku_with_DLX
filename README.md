# DLX Sudoku Solver

## Table of Contents

- [Description](#description)
- [Requirements](#requirements)
- [Build and run](#build-and-run)
- [Tests](#tests)
- [Tooling](#tooling)
- [Continuous integration](#continuous-integration)
- [Project layout](#project-layout)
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

The puzzle data files are external to this repository; the tracked `r1c.txt`,
`r5M.txt` and `r5ca.txt` can be passed directly. Paths are used as given: a
relative input name resolves from the current working directory, an absolute one
as-is. An input file is required — `solve` exits with status 2 when it is
missing.

The 729-row exact-cover matrix is built once per process and reused for every
puzzle. Puzzles whose clues contradict one another (a value repeated in a row,
column or box) have no solution: they are reported with zero solutions instead
of being searched.

Be advised that lines 13 and 14 of `puzzles.txt` are far harder than the rest:
each runs until the per-puzzle limit `kPuzzleTimeLimit` in `src/main.cpp` (2.5
seconds by default) cuts the search off. They are included in case somebody is
bored. ;<)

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
./build/release/solve input_file [output_file]
```

The `debug`, `release`, `asan` (AddressSanitizer + UBSan) and `ci` (release with
warnings as errors) presets are defined in `CMakePresets.json`. `--help` prints
the command line usage.

## Tests

```sh
ctest --preset debug
```

The test binary `sudoku_tests` covers the exact-cover solver on small
constructed matrices, puzzle parsing and formatting helpers, solution counts for
a uniquely solvable puzzle and a two-solution puzzle, and rejection of puzzles
whose clues contradict one another. Four further ctest cases drive the `solve`
binary itself: `--help`, an unknown option, a relative input path and a missing
input file.

## Tooling

```sh
cmake --build --preset debug --target format        # apply clang-format
cmake --build --preset debug --target format-check  # verify formatting
cmake --build --preset debug --target tidy          # run clang-tidy
```

## Continuous integration

`.github/workflows/ci.yml` runs on every push and pull request on
`ubuntu-latest`: configure the `ci` preset with `clang++`, build, run `ctest`,
check formatting and run clang-tidy.

## Project layout

```
src/dlx.hpp, src/dlx.cpp        Generic Algorithm X (dancing links) solver
src/sudoku.hpp, src/sudoku.cpp  Sudoku model: cached matrix, clue checks, I/O
src/main.cpp                    Command line front end
tests/test_dlx.cpp              Exact-cover solver tests
tests/test_sudoku.cpp           Sudoku, parsing, formatting and I/O tests
r1c.txt, r5M.txt, r5ca.txt      Tracked puzzle corpora (r5M and r5ca match)
CMakeLists.txt, CMakePresets.json
.clang-format, .clang-tidy, .editorconfig
.github/workflows/ci.yml        Continuous integration
.claude/                        Git guardrail hooks
```

## Contributing

Send me a pull request. I ask that you please reach out first. Thank you.

## License

### Creative Commons Zero v1.0 Universal

The Creative Commons CC0 Public Domain Dedication waives copyright interest in a
work you've created and dedicates it to the world-wide public domain. Use CC0 to
opt out of copyright entirely and ensure it has the widest reach. As with the
Unlicense and typical software licenses, CC0 disclaims warranties. CC0 is very
similar to the Unlicense.

## Acknowledgements

* Dr Knuth's *Dancing Links* Paper: http://www.ocf.berkeley.edu/~jchu/publicportal/sudoku/0011047.pdf
* Jonathan Chu's detailed explanation on turning a Sudoku grid into an exact cover problem: https://www.ocf.berkeley.edu/~jchu/publicportal/sudoku/sudoku.paper.html
