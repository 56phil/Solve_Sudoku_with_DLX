#pragma once

#include <chrono>
#include <cstddef>
#include <deque>
#include <vector>

namespace dlx {

// Knuth's Algorithm X ("dancing links") for the exact cover problem.
//
// The matrix is given one row at a time; a row is the set of columns it covers.
// `addRow` returns the row index, and `solve` reports solutions as row indices
// so the caller can map them back to its own domain (a Sudoku value, in the
// solver's case).
class Solver {
public:
  using Clock = std::chrono::steady_clock;

  explicit Solver(int columnCount);
  Solver(const Solver&) = delete;
  Solver& operator=(const Solver&) = delete;
  Solver(Solver&&) = delete;
  Solver& operator=(Solver&&) = delete;
  ~Solver() = default;

  [[nodiscard]] int columnCount() const {
    return columnCount_;
  }

  // Adds a row covering the given 0-based column indices, copying the list. The
  // indices must be distinct and in range. Returns the row index.
  int addRow(const std::vector<int>& columns);

  // Same as `addRow` without the copy: the solver keeps a pointer to `columns`.
  // The caller must keep `columns` alive and unchanged for as long as it calls
  // `fixRow` or `solve` on this solver. Never pass a temporary.
  int addRowBorrowed(const std::vector<int>& columns);

  // Forces `row` into every solution by covering its columns before the
  // search starts, as the clues of a Sudoku do.
  void fixRow(int row);

  // Enumerates exact covers, stopping after `maxSolutions` covers or once the
  // clock passes `deadline`. Each cover lists row indices, fixed rows first and
  // the remaining rows in discovery order.
  std::vector<std::vector<int>>
  solve(std::size_t maxSolutions = static_cast<std::size_t>(-1),
        Clock::time_point deadline = Clock::time_point::max());

  // True when the last `solve` call stopped because its deadline passed.
  [[nodiscard]] bool timedOut() const {
    return timedOut_;
  }

private:
  // The deadline is sampled once every this many search nodes: a clock read
  // costs more than a node visit, so checking it per node dominates the search.
  static constexpr int kClockCheckInterval = 1024;

  struct Node {
    Node* left = nullptr;
    Node* right = nullptr;
    Node* up = nullptr;
    Node* down = nullptr;
    Node* head = nullptr;
    int size = 0;
    int row = -1;
  };

  Node* newNode();
  int addRowColumns(const std::vector<int>& columns);
  void cover(Node* column);
  void uncover(Node* column);
  void search();
  void record();

  int columnCount_;
  std::deque<Node> nodes_;
  Node* root_ = nullptr;
  std::vector<Node*> columns_;
  std::deque<std::vector<int>> ownedRows_;
  std::vector<const std::vector<int>*> rows_;
  std::vector<int> fixedRows_;
  std::vector<int> current_;
  std::vector<std::vector<int>> solutions_;
  std::size_t maxSolutions_ = 0;
  Clock::time_point deadline_ = Clock::time_point::max();
  int nodesUntilClockCheck_ = 0;
  bool timedOut_ = false;
};

} // namespace dlx
