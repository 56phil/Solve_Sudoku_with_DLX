# Changelog

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and
the project uses [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Fixed

- A puzzle that arrives already complete was written twice: once as the puzzle
  and once as its solution. It is now written once, and the solution grid is no
  longer printed a second time.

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
