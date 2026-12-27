#pragma once

#include <chrono>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace sudoku {

constexpr int kSize = 9;
constexpr int kBox = 3;
constexpr int kCells = kSize * kSize;

using Grid = int[kSize][kSize]; // NOLINT(modernize-avoid-c-arrays)

enum Status : std::uint8_t {
  OK = 0,
  fileOpenError,
  fileWriteError,
};

struct Puzzle {
  std::string rawPuzzle;
  std::vector<std::string> solutions;
  double timeToSolve = 0.0;
  // True when the search stopped at the time limit, so `solutions` is partial
  // and may be empty on a puzzle that does have answers.
  bool timedOut = false;
  // True when the clues contradict one another, so there is nothing to solve.
  bool contradictoryClues = false;
};

struct SolveOptions {
  // Upper bound on the search. A non-positive duration means "no limit".
  std::chrono::steady_clock::duration timeLimit =
      std::chrono::milliseconds(2500);
  // Upper bound on the solutions kept per puzzle. Zero keeps none; the default
  // enumerates every solution.
  std::size_t maxSolutions = static_cast<std::size_t>(-1);
};

struct SolveResult {
  // Solved grids as 81-digit strings, in discovery order.
  std::vector<std::string> solutions;
  bool timedOut = false;
  // True when the clues contradict one another, so the grid was rejected
  // before any search took place.
  bool contradictoryClues = false;
};

// Parses an 81-character string of digits ('0' for a blank) into `grid`.
// Returns false when the length is wrong or a character is not a digit.
bool parsePuzzle(const std::string& rawPuzzle, Grid grid);

// 81-digit (or fewer, for partially filled grids) representation of a grid.
std::string gridToDigits(const Grid grid);

// Renders a grid exactly as the solver prints it, including the closing blank
// line.
std::string formatGrid(const Grid grid);

// Solves an already parsed puzzle. Grids with contradictory clues (a value
// twice in a row, column or box) and grids holding values outside 0..9 yield an
// empty result.
SolveResult solveGrid(const Grid grid, SolveOptions options = {});

// Solves an 81-digit puzzle string. Returns an empty result when the string is
// malformed.
SolveResult solve(const std::string& rawPuzzle, SolveOptions options = {});

// English words for a non-negative integer: 0 -> "Zero", 21 -> "Twenty One".
std::string numberToWords(long number);

// Lines of a puzzle file that hold neither a puzzle nor a "puzzle,solution"
// pair are skipped; the first kMaxReportedSkippedLines of them are listed by
// their 1-based line number and skippedLineCount counts them all.
constexpr std::size_t kMaxReportedSkippedLines = 10;

struct LoadResult {
  Status status = OK;
  std::vector<Puzzle> puzzles;
  std::vector<int> skippedLineNumbers;
  std::size_t skippedLineCount = 0;
};

// Reads puzzles from `path`, one 81-digit puzzle per line. Lines that are
// `expectedCsvLength` characters long are treated as "puzzle,solution" and only
// the puzzle is kept. Any other line is skipped and reported in the result.
LoadResult loadPuzzles(const std::string& path, int expectedCsvLength);

// Writes each puzzle followed by its solutions, then a marker line when a
// puzzle has none: "# time limit exceeded" for a search that was cut off,
// "# contradictory clues" for a grid the solver rejects. Returns
// fileWriteError when the file cannot be opened.
Status writeResults(const std::string& path,
                    const std::vector<Puzzle>& puzzles);

} // namespace sudoku
