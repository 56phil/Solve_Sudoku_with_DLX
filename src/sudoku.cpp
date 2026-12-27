#include "sudoku.hpp"

#include "dlx.hpp"

#include <array>
#include <chrono>
#include <fstream>
#include <utility>

namespace sudoku {
namespace {

constexpr int kCellCount = kSize * kSize;
constexpr int kColCount = 4 * kCellCount;     // 324 constraints
constexpr int kRowCount = kCellCount * kSize; // 729 candidate placements

// Marks a puzzle whose search hit the time limit: no 81-digit line, so reading
// the file back skips it.
constexpr const char* kTimeoutMarker = "# time limit exceeded";

// Marks a puzzle whose clues contradict one another.
constexpr const char* kContradictoryMarker = "# contradictory clues";

void buildSparseMatrix(std::vector<std::array<bool, kColCount>>& matrix) {
  for (auto& row : matrix) {
    row.fill(false);
  }

  // Constraint 1: there can only be one value in any given cell.
  int j = 0;
  int counter = 0;
  for (int i = 0; i < kRowCount; i++) { // iterate over all rows
    matrix[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] = true;
    counter++;
    if (counter >= kSize) {
      j++;
      counter = 0;
    }
  }

  // Constraint 2: there can only be one instance of a number in any given row.
  int x = 0;
  counter = 1;
  for (j = kCellCount; j < 2 * kCellCount; j++) {
    for (int i = x; i < counter * kCellCount; i += kSize) {
      matrix[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] = true;
    }
    if ((j + 1) % kSize == 0) {
      x = counter * kCellCount;
      counter++;
    } else {
      x++;
    }
  }

  // Constraint 3: there can only be one instance of a number in any given
  // column.
  j = 2 * kCellCount;
  for (int i = 0; i < kRowCount; i++) {
    matrix[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] = true;
    j++;
    if (j >= 3 * kCellCount) {
      j = 2 * kCellCount;
    }
  }

  // Constraint 4: there can only be one instance of a number in any given
  // region.
  x = 0;
  for (j = 3 * kCellCount; j < kColCount; j++) {
    for (int l = 0; l < kBox; l++) {
      for (int k = 0; k < kBox; k++) {
        const std::size_t rowIndex = static_cast<std::size_t>(x) +
                                     static_cast<std::size_t>(l * kSize) +
                                     static_cast<std::size_t>(k * kCellCount);
        matrix[rowIndex][static_cast<std::size_t>(j)] = true;
      }
    }

    const int offset = j + 1 - 3 * kCellCount;
    if (offset % (kBox * kSize) == 0) {
      x += (kBox - 1) * kCellCount + (kBox - 1) * kSize + 1;
    } else if (offset % kSize == 0) {
      x += kSize * (kBox - 1) + 1;
    } else {
      x++;
    }
  }
}

// The exact-cover matrix never changes, so the column lists of all 729 rows are
// built once and shared by every solve.
const std::vector<std::vector<int>>& placementRows() {
  static const std::vector<std::vector<int>> rows = [] {
    std::vector<std::array<bool, kColCount>> matrix(kRowCount);
    buildSparseMatrix(matrix);

    std::vector<std::vector<int>> result;
    result.reserve(kRowCount);
    for (int i = 0; i < kRowCount; ++i) {
      std::vector<int> columns;
      columns.reserve(4);
      for (int j = 0; j < kColCount; ++j) {
        if (matrix[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)]) {
          columns.push_back(j);
        }
      }
      result.push_back(std::move(columns));
    }
    return result;
  }();
  return rows;
}

// Row `index` of the exact-cover matrix is the placement of value
// `index % 9 + 1` in cell `index / 9`.
int placementCell(int index) {
  return index / kSize;
}
int placementValue(int index) {
  return index % kSize + 1;
}

} // namespace

bool parsePuzzle(const std::string& rawPuzzle, Grid grid) {
  if (rawPuzzle.size() != static_cast<std::size_t>(kCells)) {
    return false;
  }
  for (int i = 0; i < kCells; ++i) {
    const char digit = rawPuzzle[static_cast<std::size_t>(i)];
    if (digit < '0' || digit > '9') {
      return false;
    }
    grid[i / kSize][i % kSize] = digit - '0';
  }
  return true;
}

std::string gridToDigits(const Grid grid) {
  std::string digits;
  digits.reserve(static_cast<std::size_t>(kCells));
  for (int i = 0; i < kSize; ++i) {
    for (int j = 0; j < kSize; ++j) {
      const int value = grid[i][j];
      digits.push_back(static_cast<char>('0' + value));
    }
  }
  return digits;
}

std::string formatGrid(const Grid grid) {
  std::string boxBorder = "+";
  std::string rowBorder = "|";
  int counter = 1;
  for (int i = 0; i < (kSize + kBox - 1) * 2 + 1; i++) {
    boxBorder += '-';
    if (i > 0 && i % ((kBox * 2 + 1) * counter + counter - 1) == 0) {
      rowBorder += '+';
      counter++;
    } else {
      rowBorder += '-';
    }
  }
  boxBorder += '+';
  rowBorder += '|';

  std::string out;
  out += boxBorder;
  out += '\n';
  for (int i = 0; i < kSize; i++) {
    out += "| ";
    for (int j = 0; j < kSize; j++) {
      if (grid[i][j] == 0) {
        out += ". ";
      } else {
        out += std::to_string(grid[i][j]) + " ";
      }
      if ((j + 1) % kBox == 0) {
        out += "| ";
      }
    }
    out += '\n';
    if ((i + 1) % kBox == 0 && (i + 1) < kSize) {
      out += rowBorder;
      out += '\n';
    }
  }
  out += boxBorder;
  out += "\n\n";
  return out;
}

// True when no value appears twice in a row, column or box and every filled
// cell holds a value in 1..kSize. Contradictory clues have no solution, and
// covering their columns twice corrupts the solver's links.
bool cluesAreConsistent(const Grid grid) {
  std::array<unsigned, kSize> rows{};
  std::array<unsigned, kSize> columns{};
  std::array<unsigned, kSize> boxes{};
  for (int i = 0; i < kSize; ++i) {
    for (int j = 0; j < kSize; ++j) {
      const int value = grid[i][j];
      if (value == 0) {
        continue;
      }
      if (value < 0 || value > kSize) {
        return false;
      }
      const int box = (i / kBox) * kBox + j / kBox;
      const unsigned bit = 1U << static_cast<unsigned>(value);
      if ((rows[i] & bit) != 0U || (columns[j] & bit) != 0U ||
          (boxes[box] & bit) != 0U) {
        return false;
      }
      rows[i] |= bit;
      columns[j] |= bit;
      boxes[box] |= bit;
    }
  }
  return true;
}

SolveResult solveGrid(const Grid grid, SolveOptions options) {
  if (!cluesAreConsistent(grid)) {
    SolveResult rejected;
    rejected.contradictoryClues = true;
    return rejected;
  }

  dlx::Solver solver(kColCount);
  for (const std::vector<int>& columns : placementRows()) {
    solver.addRowBorrowed(columns);
  }

  for (int row = 0; row < kSize; ++row) {
    for (int column = 0; column < kSize; ++column) {
      const int value = grid[row][column];
      if (value > 0) {
        solver.fixRow((row * kSize + column) * kSize + (value - 1));
      }
    }
  }

  const bool unlimited =
      options.timeLimit <= std::chrono::steady_clock::duration::zero();
  const auto deadline =
      unlimited ? std::chrono::steady_clock::time_point::max()
                : std::chrono::steady_clock::now() + options.timeLimit;

  const std::vector<std::vector<int>> covers =
      solver.solve(options.maxSolutions, deadline);

  SolveResult result;
  result.timedOut = solver.timedOut();
  result.solutions.reserve(covers.size());
  for (const std::vector<int>& cover : covers) {
    Grid solved = {};
    for (int index : cover) {
      const int cell = placementCell(index);
      solved[cell / kSize][cell % kSize] = placementValue(index);
    }
    result.solutions.push_back(gridToDigits(solved));
  }
  return result;
}

SolveResult solve(const std::string& rawPuzzle, SolveOptions options) {
  Grid grid = {};
  if (!parsePuzzle(rawPuzzle, grid)) {
    return {};
  }
  return solveGrid(grid, options);
}

std::string numberToWords(long number) {
  // Word representation for numbers from 0 to 19.
  const std::array<std::string, 20> lessThan20 = {
      "Zero",    "One",     "Two",       "Three",    "Four",
      "Five",    "Six",     "Seven",     "Eight",    "Nine",
      "Ten",     "Eleven",  "Twelve",    "Thirteen", "Fourteen",
      "Fifteen", "Sixteen", "Seventeen", "Eighteen", "Nineteen"};

  // Word representation for multiples of 10 up to 90.
  const std::array<std::string, 10> tens = {
      "",      "",      "Twenty",  "Thirty", "Forty",
      "Fifty", "Sixty", "Seventy", "Eighty", "Ninety"};

  if (number < 20) {
    return lessThan20[static_cast<std::size_t>(number)];
  }
  if (number < 100) {
    return tens[static_cast<std::size_t>(number / 10)] +
           (number % 10 != 0
                ? " " + lessThan20[static_cast<std::size_t>(number % 10)]
                : "");
  }
  if (number < 1000) {
    return lessThan20[static_cast<std::size_t>(number / 100)] + " Hundred" +
           (number % 100 != 0 ? " " + numberToWords(number % 100) : "");
  }
  if (number < 1000000) {
    return numberToWords(number / 1000) + " Thousand" +
           (number % 1000 != 0 ? " " + numberToWords(number % 1000) : "");
  }
  if (number < 1000000000) {
    return numberToWords(number / 1000000) + " Million" +
           (number % 1000000 != 0 ? " " + numberToWords(number % 1000000) : "");
  }
  return numberToWords(number / 1000000000) + " Billion" +
         (number % 1000000000 != 0 ? " " + numberToWords(number % 1000000000)
                                   : "");
}

LoadResult loadPuzzles(const std::string& path, int expectedCsvLength) {
  // One line one puzzle. Line size must equal kCells or expectedCsvLength.
  LoadResult result;
  std::ifstream inFile(path.c_str());
  if (!inFile.is_open()) {
    result.status = fileOpenError;
    return result;
  }

  int lineNumber = 0;
  std::string line;
  while (std::getline(inFile, line)) {
    ++lineNumber;
    // A "puzzle,solution" line is accepted for its puzzle half only; anything
    // else on the line is not read.
    if (static_cast<int>(line.size()) == expectedCsvLength &&
        line[static_cast<std::size_t>(kCells)] == ',') {
      line.resize(static_cast<std::size_t>(kCells));
    }
    if (static_cast<int>(line.size()) != kCells) {
      ++result.skippedLineCount;
      if (result.skippedLineNumbers.size() < kMaxReportedSkippedLines) {
        result.skippedLineNumbers.push_back(lineNumber);
      }
      continue;
    }
    Puzzle puzzle;
    puzzle.rawPuzzle = line;
    result.puzzles.push_back(std::move(puzzle));
  }
  return result;
}

Status writeResults(const std::string& path,
                    const std::vector<Puzzle>& puzzles) {
  std::ofstream outFile(path.c_str());
  if (!outFile.is_open()) {
    return fileWriteError;
  }
  for (const Puzzle& puzzle : puzzles) {
    outFile << puzzle.rawPuzzle << '\n';
    for (const std::string& solution : puzzle.solutions) {
      if (solution == puzzle.rawPuzzle) {
        continue; // a complete grid is its own solution: write it once
      }
      outFile << solution << '\n';
    }
    if (puzzle.timedOut) {
      outFile << kTimeoutMarker << '\n';
    }
    if (puzzle.contradictoryClues) {
      outFile << kContradictoryMarker << '\n';
    }
  }
  return OK;
}

} // namespace sudoku
