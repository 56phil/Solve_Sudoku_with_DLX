/*
 main.cpp
 Solve Sudoku with DLX

 Created by Philip Huffman on 25MAY23.
 Copyright © 2023 Philip Huffman. All rights reserved.

 Command line front end around the exact-cover solver in src/sudoku.cpp.
*/

#include "sudoku.hpp"

#include <chrono>
#include <iostream>
#include <limits>
#include <locale>
#include <string>
#include <vector>

namespace {

// Data files live wherever the caller keeps them: paths are used as given, so
// relative names resolve from the current working directory.
constexpr int kExpectedCsvLength = 163;           // 81 digits + ',' + 81 digits
constexpr long long kMaxTimeLimitMs = 86'400'000; // one day

// Each way the run can fail gets its own status, so a wrapper script can tell
// a bad file from a bad invocation. A results file that cannot be written is
// reported ahead of skipped input lines.
constexpr int kExitOk = 0;
constexpr int kExitInputFile = 1;
constexpr int kExitUsage = 2;
constexpr int kExitOutputFile = 3;
constexpr int kExitSkippedLines = 4;

// Parses a non-negative decimal integer no greater than `limit`.
bool parseInteger(const char* text, long long limit, long long& value) {
  if (text == nullptr || text[0] == '\0') {
    return false;
  }
  long long parsed = 0;
  for (const char* digitText = text; *digitText != '\0'; ++digitText) {
    if (*digitText < '0' || *digitText > '9') {
      return false;
    }
    const long long digit = *digitText - '0';
    if (parsed > (limit - digit) / 10) {
      return false; // would exceed `limit`
    }
    parsed = parsed * 10 + digit;
  }
  value = parsed;
  return true;
}

void printUsage(std::ostream& out, const char* program) {
  out << "Usage: " << program << " [--help] [--version] [--time-limit <ms>]\n"
      << "       [--max-solutions <n> | --first] input_file [output_file]\n"
      << "\n"
      << "Solves every Sudoku in input_file with Knuth's Algorithm DLX.\n"
      << "Puzzles are one 81-digit line each; a 163-character\n"
      << "\"puzzle,solution\" line is accepted and only the puzzle is kept.\n"
      << "Paths are used as given: a relative input_file resolves from the\n"
      << "current working directory.\n"
      << "\n"
      << "  --version           print the version and exit\n"
      << "  --time-limit <ms>   per-puzzle limit in milliseconds, 0 for no\n"
      << "                      limit (default 2500, at most "
      << kMaxTimeLimitMs << ")\n"
      << "  --max-solutions <n> stop a puzzle after n solutions\n"
      << "  --first             same as --max-solutions 1\n"
      << "\n"
      << "Grids are labelled: \"puzzle:\" for the input line, \"solution "
         "<n>:\"\n"
      << "for each answer. An output file holds each puzzle and its "
         "solutions,\n"
      << "plus a marker line for a puzzle with none: \"# time limit "
         "exceeded\"\n"
      << "when the search was cut off, \"# contradictory clues\" when the "
         "grid\n"
      << "was rejected.\n"
      << "\n"
      << "Exit status: 0 success, 1 input file not opened, 2 bad command\n"
      << "line, 3 output file not written, 4 lines of the input skipped.\n";
}

} // namespace

int main(int argc, char* argv[]) {
  std::locale mylocale("");  // get global locale
  std::cout.imbue(mylocale); // imbue global locale

  std::string inFileName;
  std::string outFileName;
  sudoku::SolveOptions options;

  for (int i = 1; i < argc; ++i) {
    const std::string arg(argv[i]);
    if (arg == "-h" || arg == "--help") {
      printUsage(std::cout, argv[0]);
      return kExitOk;
    }
    if (arg == "--version") {
      std::cout << "solve " << SUDOKU_DLX_VERSION << '\n';
      return kExitOk;
    }
    if (arg == "--time-limit") {
      long long milliseconds = 0;
      if (i + 1 >= argc ||
          !parseInteger(argv[i + 1], kMaxTimeLimitMs, milliseconds)) {
        std::cerr << "--time-limit needs a number of milliseconds from 0 to "
                  << kMaxTimeLimitMs << ".\n";
        return kExitUsage;
      }
      ++i;
      options.timeLimit = std::chrono::milliseconds(milliseconds);
      continue;
    }
    if (arg == "--max-solutions" || arg == "--first") {
      long long count = 1;
      if (arg == "--max-solutions") {
        if (i + 1 >= argc ||
            !parseInteger(argv[i + 1], std::numeric_limits<long long>::max(),
                          count) ||
            count < 1) {
          std::cerr << "--max-solutions needs a positive number.\n";
          return kExitUsage;
        }
        ++i;
      }
      options.maxSolutions = static_cast<std::size_t>(count);
      continue;
    }
    if (!arg.empty() && arg.front() == '-') {
      std::cerr << "Unknown option: " << arg << '\n';
      printUsage(std::cerr, argv[0]);
      return kExitUsage;
    }
    if (inFileName.empty()) {
      inFileName = arg;
    } else if (outFileName.empty()) {
      outFileName = arg;
    } else {
      std::cerr << "Unexpected argument: " << arg << '\n';
      printUsage(std::cerr, argv[0]);
      return kExitUsage;
    }
  }

  if (inFileName.empty()) {
    std::cerr << "No input file given.\n";
    printUsage(std::cerr, argv[0]);
    return kExitUsage;
  }

  sudoku::LoadResult load = sudoku::loadPuzzles(inFileName, kExpectedCsvLength);
  if (load.status != sudoku::OK) {
    // No run to report: writing an empty results file here would look like a
    // corpus with no solutions.
    std::cerr << "Could not open puzzle file: " << inFileName << '\n';
    return kExitInputFile;
  }
  std::vector<sudoku::Puzzle>& puzzles = load.puzzles;
  int returnCode = load.skippedLineCount > 0 ? kExitSkippedLines : kExitOk;
  for (int number : load.skippedLineNumbers) {
    std::cerr << "Line " << number << " is not a puzzle: skipped.\n";
  }
  if (load.skippedLineCount > load.skippedLineNumbers.size()) {
    std::cerr << (load.skippedLineCount - load.skippedLineNumbers.size())
              << " more lines skipped.\n";
  }

  const auto start = std::chrono::steady_clock::now();

  int counter = 1;
  int totalSolutionsFound = 0;
  int puzzlesTimedOut = 0;
  for (sudoku::Puzzle& puzzle : puzzles) {
    const auto puzzleStart = std::chrono::steady_clock::now();

    sudoku::Grid grid = {};
    if (!sudoku::parsePuzzle(puzzle.rawPuzzle, grid)) {
      continue;
    }
    // The grid of the input line and the grid of a solution are both printed in
    // the boxed layout, so each one is labelled: a complete, contradictory line
    // read back from an old results file must not pass for one of our answers.
    std::cout << "puzzle:\n" << sudoku::formatGrid(grid);

    const sudoku::SolveResult result = sudoku::solveGrid(grid, options);
    if (result.contradictoryClues) {
      std::cerr << "Contradictory clues: no solution.\n";
    } else if (result.timedOut) {
      std::cerr << "Time limit exceeded.\n";
    }

    int solutionNumber = 1;
    for (const std::string& digits : result.solutions) {
      if (digits == puzzle.rawPuzzle) {
        continue; // already shown as the puzzle grid above
      }
      sudoku::Grid solved = {};
      sudoku::parsePuzzle(digits, solved);
      std::cout << "solution " << solutionNumber++ << ":\n"
                << sudoku::formatGrid(solved);
    }

    puzzle.solutions = result.solutions;
    puzzle.timedOut = result.timedOut;
    puzzle.contradictoryClues = result.contradictoryClues;
    const auto puzzleEnd = std::chrono::steady_clock::now();
    puzzle.timeToSolve =
        std::chrono::duration_cast<std::chrono::duration<double>>(puzzleEnd -
                                                                  puzzleStart)
            .count();

    const long solutionCount = static_cast<long>(result.solutions.size());
    std::string sol1 = sudoku::numberToWords(solutionCount);
    sol1 += " solution";
    sol1 += (solutionCount != 1 ? "s" : "");
    sol1 += " identified.\n";

    std::cout << counter++ << ". Execution time: " << puzzle.timeToSolve
              << " seconds\n"
              << sol1;

    totalSolutionsFound += static_cast<int>(result.solutions.size());
    if (result.timedOut) {
      ++puzzlesTimedOut;
    }
  }

  if (!outFileName.empty() &&
      sudoku::writeResults(outFileName, puzzles) != sudoku::OK) {
    std::cerr << "Could not write results to: " << outFileName << '\n';
    returnCode = kExitOutputFile;
  }
  const long puzzleCount = static_cast<long>(puzzles.size());
  std::cout << "\n\n"
            << sudoku::numberToWords(puzzleCount)
            << (puzzleCount == 1 ? " puzzle processed.\n"
                                 : " puzzles processed.\n")
            << "A total of " << sudoku::numberToWords(totalSolutionsFound)
            << (totalSolutionsFound == 1 ? " solution identified.\n"
                                         : " solutions identified.\n");
  if (puzzlesTimedOut > 0) {
    std::cout << sudoku::numberToWords(puzzlesTimedOut)
              << (puzzlesTimedOut == 1 ? " puzzle hit the time limit.\n"
                                       : " puzzles hit the time limit.\n");
  }

  const auto end = std::chrono::steady_clock::now();
  const auto duration =
      std::chrono::duration_cast<std::chrono::milliseconds>(end - start);
  std::cout << "Duration: " << duration.count() << " milliseconds\n";

  return returnCode;
}
