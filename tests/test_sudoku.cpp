#include "sudoku.hpp"

#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

namespace {

namespace fs = std::filesystem;

const std::string kPuzzle =
    "530070000600195000098000060800060003400803001700020006060000280000419005"
    "000080079";
const std::string kSolution =
    "534678912672195348198342567859761423426853791713924856961537284287419635"
    "345286179";

// kSolution with the unavoidable rectangle (rows 0 and 3, columns 3 and 4)
// blanked out; swapping those four digits gives a second solution.
const std::string kAmbiguousPuzzle =
    "534008912672195348198342567859001423426853791713924856961537284287419635"
    "345286179";
const std::string kAlternateSolution =
    "534768912672195348198342567859671423426853791713924856961537284287419635"
    "345286179";

bool isValidSolution(const std::string& digits) {
  sudoku::Grid grid = {};
  if (!sudoku::parsePuzzle(digits, grid)) {
    return false;
  }
  for (int i = 0; i < sudoku::kSize; ++i) {
    bool rows[sudoku::kSize + 1] = {};
    bool columns[sudoku::kSize + 1] = {};
    for (int j = 0; j < sudoku::kSize; ++j) {
      const int rowValue = grid[i][j];
      if (rowValue < 1 || rowValue > sudoku::kSize || rows[rowValue]) {
        return false;
      }
      rows[rowValue] = true;
      const int columnValue = grid[j][i];
      if (columnValue < 1 || columnValue > sudoku::kSize ||
          columns[columnValue]) {
        return false;
      }
      columns[columnValue] = true;
    }
  }
  for (int boxRow = 0; boxRow < sudoku::kSize; boxRow += sudoku::kBox) {
    for (int boxColumn = 0; boxColumn < sudoku::kSize;
         boxColumn += sudoku::kBox) {
      bool seen[sudoku::kSize + 1] = {};
      for (int i = 0; i < sudoku::kBox; ++i) {
        for (int j = 0; j < sudoku::kBox; ++j) {
          const int value = grid[boxRow + i][boxColumn + j];
          if (value < 1 || value > sudoku::kSize || seen[value]) {
            return false;
          }
          seen[value] = true;
        }
      }
    }
  }
  return true;
}

// True when every clue of `puzzle` keeps its value in `solution`.
bool isCompletion(const std::string& puzzle, const std::string& solution) {
  if (puzzle.size() != solution.size()) {
    return false;
  }
  for (std::size_t i = 0; i < puzzle.size(); ++i) {
    if (puzzle[i] != '0' && puzzle[i] != solution[i]) {
      return false;
    }
  }
  return true;
}

} // namespace

TEST_CASE("parsePuzzle accepts 81 digits", "[parse]") {
  sudoku::Grid grid = {};
  REQUIRE(sudoku::parsePuzzle(kPuzzle, grid));
  CHECK(grid[0][0] == 5);
  CHECK(grid[0][1] == 3);
  CHECK(grid[0][2] == 0);
  CHECK(grid[8][8] == 9);
  CHECK(sudoku::gridToDigits(grid) == kPuzzle);
}

TEST_CASE("parsePuzzle rejects malformed input", "[parse]") {
  sudoku::Grid grid = {};
  CHECK_FALSE(sudoku::parsePuzzle(std::string(80, '0'), grid));
  CHECK_FALSE(sudoku::parsePuzzle(std::string(82, '0'), grid));

  std::string bad = kPuzzle;
  bad[3] = 'x';
  CHECK_FALSE(sudoku::parsePuzzle(bad, grid));
}

TEST_CASE("formatGrid renders the boxed layout", "[format]") {
  sudoku::Grid grid = {};
  REQUIRE(sudoku::parsePuzzle(kPuzzle, grid));

  const std::string expected = "+-----------------------+\n"
                               "| 5 3 . | . 7 . | . . . | \n"
                               "| 6 . . | 1 9 5 | . . . | \n"
                               "| . 9 8 | . . . | . 6 . | \n"
                               "|-------+-------+-------|\n"
                               "| 8 . . | . 6 . | . . 3 | \n"
                               "| 4 . . | 8 . 3 | . . 1 | \n"
                               "| 7 . . | . 2 . | . . 6 | \n"
                               "|-------+-------+-------|\n"
                               "| . 6 . | . . . | 2 8 . | \n"
                               "| . . . | 4 1 9 | . . 5 | \n"
                               "| . . . | . 8 . | . 7 9 | \n"
                               "+-----------------------+\n"
                               "\n";
  CHECK(sudoku::formatGrid(grid) == expected);
}

TEST_CASE("numberToWords spells integers", "[format]") {
  CHECK(sudoku::numberToWords(0) == "Zero");
  CHECK(sudoku::numberToWords(19) == "Nineteen");
  CHECK(sudoku::numberToWords(21) == "Twenty One");
  CHECK(sudoku::numberToWords(100) == "One Hundred");
  CHECK(sudoku::numberToWords(1234) == "One Thousand Two Hundred Thirty Four");
  CHECK(sudoku::numberToWords(1000000) == "One Million");
}

TEST_CASE("a well formed puzzle has one solution", "[solve]") {
  sudoku::SolveOptions options;
  options.timeLimit = std::chrono::seconds(10);

  const sudoku::SolveResult result = sudoku::solve(kPuzzle, options);
  REQUIRE(result.solutions.size() == 1);
  CHECK_FALSE(result.timedOut);
  CHECK(result.solutions.front() == kSolution);
  CHECK(isValidSolution(result.solutions.front()));
}

TEST_CASE("an ambiguous puzzle has two solutions", "[solve]") {
  sudoku::SolveOptions options;
  options.timeLimit = std::chrono::seconds(10);

  const sudoku::SolveResult result = sudoku::solve(kAmbiguousPuzzle, options);
  REQUIRE(result.solutions.size() == 2);
  for (const std::string& solution : result.solutions) {
    CHECK(isValidSolution(solution));
  }
  const auto& solutions = result.solutions;
  CHECK(std::find(solutions.begin(), solutions.end(), kSolution) !=
        solutions.end());
  CHECK(std::find(solutions.begin(), solutions.end(), kAlternateSolution) !=
        solutions.end());
}

TEST_CASE("a solution limit stops the Sudoku search", "[solve]") {
  sudoku::SolveOptions options;
  options.timeLimit = std::chrono::seconds(10);
  options.maxSolutions = 1;

  const sudoku::SolveResult result = sudoku::solve(kAmbiguousPuzzle, options);
  REQUIRE(result.solutions.size() == 1);
  CHECK_FALSE(result.timedOut);
  CHECK(isValidSolution(result.solutions.front()));
}

TEST_CASE("contradictory clues have no solutions", "[solve]") {
  sudoku::Grid solved = {};
  REQUIRE(sudoku::parsePuzzle(kSolution, solved));

  auto copyOfSolved = [&solved](sudoku::Grid grid) {
    std::copy(&solved[0][0], &solved[0][0] + sudoku::kCells, &grid[0][0]);
  };

  sudoku::Grid rowDuplicate = {};
  copyOfSolved(rowDuplicate);
  rowDuplicate[0][1] = rowDuplicate[0][0];
  INFO("duplicate value in a row");
  const sudoku::SolveResult rowResult = sudoku::solveGrid(rowDuplicate);
  CHECK(rowResult.solutions.empty());
  CHECK_FALSE(rowResult.timedOut);
  CHECK(rowResult.contradictoryClues);

  sudoku::Grid columnDuplicate = {};
  copyOfSolved(columnDuplicate);
  columnDuplicate[1][0] = columnDuplicate[0][0];
  INFO("duplicate value in a column");
  const sudoku::SolveResult columnResult = sudoku::solveGrid(columnDuplicate);
  CHECK(columnResult.solutions.empty());
  CHECK_FALSE(columnResult.timedOut);

  sudoku::Grid boxDuplicate = {};
  copyOfSolved(boxDuplicate);
  boxDuplicate[1][1] = boxDuplicate[0][0];
  INFO("duplicate value in a box");
  const sudoku::SolveResult boxResult = sudoku::solveGrid(boxDuplicate);
  CHECK(boxResult.solutions.empty());
  CHECK_FALSE(boxResult.timedOut);

  sudoku::Grid outOfRange = {};
  copyOfSolved(outOfRange);
  outOfRange[4][4] = sudoku::kSize + 1;
  INFO("value outside 0..9");
  CHECK(sudoku::solveGrid(outOfRange).solutions.empty());
}

TEST_CASE("solve rejects a malformed puzzle", "[solve]") {
  CHECK(sudoku::solve("123").solutions.empty());
}

TEST_CASE("loadPuzzles reads puzzle lines", "[io]") {
  const fs::path directory = fs::temp_directory_path() / "sudoku_dlx_test_load";
  fs::remove_all(directory);
  fs::create_directories(directory);
  const fs::path file = directory / "puzzles.txt";
  {
    std::ofstream out(file);
    out << kPuzzle << '\n';
    out << kPuzzle << ',' << kSolution << '\n';
    out << "not a puzzle\n";
  }

  const sudoku::LoadResult load = sudoku::loadPuzzles(file.string(), 163);
  CHECK(load.status == sudoku::OK);
  REQUIRE(load.puzzles.size() == 2);
  CHECK(load.puzzles[0].rawPuzzle == kPuzzle);
  CHECK(load.puzzles[1].rawPuzzle == kPuzzle);
  REQUIRE(load.skippedLineNumbers.size() == 1);
  CHECK(load.skippedLineNumbers[0] == 3);
  CHECK(load.skippedLineCount == 1);

  fs::remove_all(directory);
}

TEST_CASE("loadPuzzles reports a missing file", "[io]") {
  const sudoku::LoadResult load = sudoku::loadPuzzles(
      (fs::temp_directory_path() / "sudoku_dlx_no_such_file.txt").string(),
      163);
  CHECK(load.status == sudoku::fileOpenError);
  CHECK(load.puzzles.empty());
}

TEST_CASE("writeResults round trips puzzles and solutions", "[io]") {
  const fs::path directory =
      fs::temp_directory_path() / "sudoku_dlx_test_write";
  fs::remove_all(directory);
  fs::create_directories(directory);
  const fs::path file = directory / "solutions.txt";

  sudoku::Puzzle puzzle;
  puzzle.rawPuzzle = kPuzzle;
  puzzle.solutions = {kSolution};
  std::vector<sudoku::Puzzle> puzzles = {puzzle};

  CHECK(sudoku::writeResults(file.string(), puzzles) == sudoku::OK);

  std::ifstream in(file);
  std::string first;
  std::string second;
  std::getline(in, first);
  std::getline(in, second);
  CHECK(first == kPuzzle);
  CHECK(second == kSolution);

  CHECK(sudoku::writeResults((directory / "missing" / "out.txt").string(),
                             puzzles) == sudoku::fileWriteError);

  fs::remove_all(directory);
}

TEST_CASE("writeResults writes a solved grid once", "[io]") {
  const fs::path directory =
      fs::temp_directory_path() / "sudoku_dlx_test_solved_grid";
  fs::remove_all(directory);
  fs::create_directories(directory);
  const fs::path file = directory / "results.txt";

  sudoku::Puzzle solved;
  solved.rawPuzzle = kSolution;
  solved.solutions = {kSolution};

  REQUIRE(sudoku::writeResults(file.string(), {solved}) == sudoku::OK);

  std::ifstream in(file);
  std::vector<std::string> lines;
  std::string line;
  while (std::getline(in, line)) {
    lines.push_back(line);
  }
  REQUIRE(lines.size() == 1);
  CHECK(lines[0] == kSolution);

  fs::remove_all(directory);
}

TEST_CASE("writeResults marks a puzzle cut off by the time limit", "[io]") {
  const fs::path directory =
      fs::temp_directory_path() / "sudoku_dlx_test_timeout";
  fs::remove_all(directory);
  fs::create_directories(directory);
  const fs::path file = directory / "results.txt";

  sudoku::Puzzle solvedPuzzle;
  solvedPuzzle.rawPuzzle = kPuzzle;
  solvedPuzzle.solutions = {kSolution};

  sudoku::Puzzle cutOffPuzzle;
  cutOffPuzzle.rawPuzzle = kAmbiguousPuzzle;
  cutOffPuzzle.timedOut = true;

  const std::vector<sudoku::Puzzle> written = {solvedPuzzle, cutOffPuzzle};
  REQUIRE(sudoku::writeResults(file.string(), written) == sudoku::OK);

  std::ifstream in(file);
  std::vector<std::string> lines;
  std::string line;
  while (std::getline(in, line)) {
    lines.push_back(line);
  }
  REQUIRE(lines.size() == 4);
  CHECK(lines[0] == kPuzzle);
  CHECK(lines[1] == kSolution);
  CHECK(lines[2] == kAmbiguousPuzzle);
  CHECK(lines[3] == "# time limit exceeded");

  fs::remove_all(directory);
}

TEST_CASE("writeResults marks a grid whose clues contradict", "[io]") {
  const fs::path directory =
      fs::temp_directory_path() / "sudoku_dlx_test_contradictory";
  fs::remove_all(directory);
  fs::create_directories(directory);
  const fs::path file = directory / "results.txt";

  sudoku::Puzzle rejected;
  rejected.rawPuzzle = kAmbiguousPuzzle;
  rejected.contradictoryClues = true;

  REQUIRE(sudoku::writeResults(file.string(), {rejected}) == sudoku::OK);

  std::ifstream in(file);
  std::vector<std::string> lines;
  std::string line;
  while (std::getline(in, line)) {
    lines.push_back(line);
  }
  REQUIRE(lines.size() == 2);
  CHECK(lines[0] == kAmbiguousPuzzle);
  CHECK(lines[1] == "# contradictory clues");

  fs::remove_all(directory);
}

TEST_CASE("a puzzle,solution line needs its comma", "[io]") {
  const fs::path directory =
      fs::temp_directory_path() / "sudoku_dlx_test_csv_separator";
  fs::remove_all(directory);
  fs::create_directories(directory);
  const fs::path file = directory / "puzzles.txt";
  {
    std::ofstream out(file);
    // 81 digits + 81 digits: the right length, but not a "puzzle,solution"
    // line, so the loader must not take its first 81 characters as a puzzle.
    out << kPuzzle << 'x' << kSolution << '\n';
  }

  const sudoku::LoadResult load = sudoku::loadPuzzles(file.string(), 163);
  CHECK(load.status == sudoku::OK);
  CHECK(load.puzzles.empty());
  REQUIRE(load.skippedLineNumbers.size() == 1);
  CHECK(load.skippedLineNumbers[0] == 1);
  CHECK(load.skippedLineCount == 1);

  fs::remove_all(directory);
}

TEST_CASE("the tracked corpus solves to one solution each", "[corpus]") {
  const sudoku::LoadResult load =
      sudoku::loadPuzzles(std::string(SUDOKU_DATA_DIR) + "/r5M.txt", 163);
  REQUIRE(load.status == sudoku::OK);
  CHECK(load.skippedLineCount == 0);
  REQUIRE(load.puzzles.size() == 7463);

  sudoku::SolveOptions options;
  options.timeLimit = std::chrono::seconds(10);

  std::size_t timedOut = 0;
  std::size_t notUnique = 0;
  std::size_t notCompletions = 0;
  for (const sudoku::Puzzle& puzzle : load.puzzles) {
    const sudoku::SolveResult result = sudoku::solve(puzzle.rawPuzzle, options);
    if (result.timedOut) {
      ++timedOut;
    }
    if (result.solutions.size() != 1) {
      ++notUnique;
      continue;
    }
    const std::string& solution = result.solutions.front();
    if (!isValidSolution(solution) ||
        !isCompletion(puzzle.rawPuzzle, solution)) {
      ++notCompletions;
    }
  }
  CHECK(timedOut == 0);
  CHECK(notUnique == 0);
  CHECK(notCompletions == 0);
}
