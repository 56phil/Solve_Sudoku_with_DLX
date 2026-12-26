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
#include <locale>
#include <string>
#include <vector>

namespace {

// Where the bundled puzzle files used to live. Data files are external now;
// pass an explicit path (absolute paths bypass this prefix) to override.
constexpr const char* kDataPath = "/Users/prh/code/txt/";
constexpr int kExpectedCsvLength = 163; // 81 digits + ',' + 81 digits
constexpr auto kPuzzleTimeLimit = std::chrono::milliseconds(2500);

void printUsage(std::ostream& out, const char* program) {
  out << "Usage: " << program << " [--help] [input_file [output_file]]\n"
      << "\n"
      << "Solves every Sudoku in input_file with Knuth's Algorithm DLX.\n"
      << "Puzzles are one 81-digit line each; a 163-character\n"
      << "\"puzzle,solution\" line is accepted and only the puzzle is kept.\n"
      << "Relative input_file names are looked up under " << kDataPath << ".\n";
}

bool isAbsolutePath(const std::string& path) {
  return !path.empty() && path.front() == '/';
}

} // namespace

int main(int argc, char* argv[]) {
  std::locale mylocale("");  // get global locale
  std::cout.imbue(mylocale); // imbue global locale

  std::string inFileName;
  std::string outFileName;

  for (int i = 1; i < argc; ++i) {
    const std::string arg(argv[i]);
    if (arg == "-h" || arg == "--help") {
      printUsage(std::cout, argv[0]);
      return sudoku::OK;
    }
    if (!arg.empty() && arg.front() == '-' && arg != "-") {
      std::cerr << "Unknown option: " << arg << '\n';
      printUsage(std::cerr, argv[0]);
      return 2;
    }
    if (inFileName.empty()) {
      inFileName = arg;
    } else if (outFileName.empty()) {
      outFileName = arg;
    } else {
      std::cerr << "Unexpected argument: " << arg << '\n';
      printUsage(std::cerr, argv[0]);
      return 2;
    }
  }

  const std::string inFilePath = isAbsolutePath(inFileName)
                                     ? inFileName
                                     : std::string(kDataPath) + inFileName;

  std::vector<sudoku::Puzzle> puzzles;
  int returnCode = sudoku::loadPuzzles(inFilePath, kExpectedCsvLength, puzzles);
  if (returnCode != sudoku::OK) {
    std::cerr << "Could not open puzzle file: " << inFilePath << '\n';
    puzzles.clear();
  }

  const auto start = std::chrono::steady_clock::now();

  int counter = 1;
  int totalSolutionsFound = 0;
  for (sudoku::Puzzle& puzzle : puzzles) {
    const auto puzzleStart = std::chrono::steady_clock::now();

    sudoku::Grid grid = {};
    if (!sudoku::parsePuzzle(puzzle.rawPuzzle, grid)) {
      puzzle.state = sudoku::str2matErr;
      continue;
    }
    std::cout << sudoku::formatGrid(grid);

    sudoku::SolveOptions options;
    options.timeLimit = kPuzzleTimeLimit;
    const sudoku::SolveResult result = sudoku::solveGrid(grid, options);
    if (result.timedOut) {
      std::cerr << "Time limit exceeded.\n";
    }

    for (const std::string& digits : result.solutions) {
      sudoku::Grid solved = {};
      sudoku::parsePuzzle(digits, solved);
      std::cout << sudoku::formatGrid(solved);
    }

    puzzle.solutions = result.solutions;
    puzzle.state = result.solutions.empty() ? sudoku::noSolution : sudoku::OK;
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
  }

  sudoku::writeResults(outFileName, puzzles);
  std::cout << "\n\n"
            << sudoku::numberToWords(static_cast<long>(puzzles.size()))
            << " puzzles processed.\nA total of "
            << sudoku::numberToWords(totalSolutionsFound)
            << " solutions identified.\n";

  const auto end = std::chrono::steady_clock::now();
  const auto duration =
      std::chrono::duration_cast<std::chrono::milliseconds>(end - start);
  std::cout << "Duration: " << duration.count() << " milliseconds\n";

  return returnCode;
}
