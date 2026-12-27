# Changelog

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and
the project uses [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.2.4] - 2026-12-27

### Added

- `--version` prints `solve` and the version, which CMake defines once from
  `project(VERSION)`.
- A test case solves the tracked `r5M.txt`: all 7,463 puzzles have exactly one
  solution, and that solution keeps every clue.
- Four ctest cases pin the command line contract: `--version`, a lone `-`, a
  results file that cannot be written, and a line that is not a puzzle.

### Changed

- Each failure now has its own exit status: 0 success, 1 the input file could
  not be opened, 2 the command line was wrong, 3 the results file could not be
  written, 4 lines of the input were skipped. A results file that cannot be
  written no longer shares the usage-error status, and the README no longer
  claims that a missing input file exits with status 2.
- A lone `-` is an unknown option (status 2); it used to be opened as a file
  named `-`.

### Fixed

- A line that is neither an 81-digit puzzle nor a `puzzle,solution` pair is
  reported on STDERR by line number — the first ten, then a count of the rest —
  and counted in the exit status instead of being dropped silently, so a
  truncated or corrupt data file no longer passes for a clean run.
- A 163-character line is only read as a `puzzle,solution` pair when byte 81 is
  a comma; previously its first 81 characters were taken whatever followed.

### Removed

- `sudoku::isSolution`, which only the tests called.

## [0.2.3] - 2026-12-27

### Added

- `r5M.txt` grows from 4,998 to 7,463 puzzles: every puzzle of the magictour
  top1465 list and 1,000 entries sampled across the Sudoku Exchange
  `diabolical` set. Each added puzzle has exactly one solution and duplicates
  no existing one, exactly or under digit relabelling and grid symmetry.
- `r1c.txt` gains the 21-clue Platinum Blonde puzzle as line 101.
- The README credits Karl Hajal's 2017 DLX Sudoku solver, the implementation
  this project's code descends from.

### Changed

- The two CLI tests that read `r1c.txt` expect the line
  `One Hundred One puzzles processed`.

## [0.2.2] - 2026-12-26

### Changed

- The README carries the continuous integration badge and links the changelog
  and the releases page, with the changelog listed in its table of contents.

## [0.2.1] - 2026-12-26

### Changed

- `r1c.txt` and `r5M.txt` now hold only puzzles — 100 and 4,998 lines. The
  alternating solution lines an older run had recorded were dropped: 4,977 of
  them were not valid grids.
- Printed grids are labelled `puzzle:` and `solution <n>:`; a complete grid read
  back from an old results file used to pass for an answer.

### Fixed

- A puzzle that arrives already complete was written twice: once as the puzzle
  and once as its solution. It is now written once, and the solution grid is no
  longer printed a second time.
- A grid whose clues contradict one another is reported as `Contradictory
  clues: no solution.` and marked `# contradictory clues` in the results file
  instead of quietly producing zero solutions.

## [0.2.0] - 2026-12-26

### Added

- `--time-limit <ms>`, `--max-solutions <n>` and `--first` bound the search for
  each puzzle; `0` milliseconds means no limit. Previously the 2.5 second limit
  was hardcoded.
- A puzzle whose search the time limit cut off is followed by the marker line
  `# time limit exceeded` in the results file and counted in the run summary.
- `g++` and AddressSanitizer + UBSan jobs in continuous integration.

### Changed

- A missing input file now ends the run immediately: no results file is written
  and no summary is printed.

### Removed

- `r5ca.txt`, byte-identical to `r5M.txt`.

## [0.1.0]

First version: a generic dancing-links solver, the Sudoku exact-cover model
with a per-process cached matrix, clue validation and the batch command line
front end. This version was never tagged.
