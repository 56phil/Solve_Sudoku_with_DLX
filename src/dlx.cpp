#include "dlx.hpp"

namespace dlx {

Solver::Solver(int columnCount) : columnCount_(columnCount) {
  root_ = newNode();
  root_->head = root_;

  Node* previous = root_;
  columns_.reserve(static_cast<std::size_t>(columnCount));
  for (int i = 0; i < columnCount; ++i) {
    Node* column = newNode();
    column->head = column;
    column->left = previous;
    column->right = root_;
    previous->right = column;
    previous = column;
    columns_.push_back(column);
  }
  root_->left = previous;
}

Solver::Node* Solver::newNode() {
  nodes_.emplace_back();
  Node* node = &nodes_.back();
  node->left = node;
  node->right = node;
  node->up = node;
  node->down = node;
  node->head = node;
  return node;
}

int Solver::addRow(const std::vector<int>& columns) {
  ownedRows_.push_back(columns);
  return addRowColumns(ownedRows_.back());
}

int Solver::addRowBorrowed(const std::vector<int>& columns) {
  return addRowColumns(columns);
}

int Solver::addRowColumns(const std::vector<int>& columns) {
  const int row = static_cast<int>(rows_.size());
  rows_.push_back(&columns);

  Node* first = nullptr;
  for (int columnIndex : columns) {
    Node* column = columns_[static_cast<std::size_t>(columnIndex)];
    Node* node = newNode();
    node->row = row;
    node->head = column;

    if (first == nullptr) {
      first = node;
    } else {
      node->left = first->left;
      node->right = first;
      first->left->right = node;
      first->left = node;
    }

    node->down = column;
    node->up = column->up;
    column->up->down = node;
    column->up = node;
    if (column->down == column) {
      column->down = node;
    }
    ++column->size;
  }
  return row;
}

void Solver::fixRow(int row) {
  fixedRows_.push_back(row);
  for (int columnIndex : *rows_[static_cast<std::size_t>(row)]) {
    cover(columns_[static_cast<std::size_t>(columnIndex)]);
  }
}

void Solver::cover(Node* column) {
  column->left->right = column->right;
  column->right->left = column->left;
  for (Node* rowNode = column->down; rowNode != column;
       rowNode = rowNode->down) {
    for (Node* node = rowNode->right; node != rowNode; node = node->right) {
      node->down->up = node->up;
      node->up->down = node->down;
      --node->head->size;
    }
  }
}

void Solver::uncover(Node* column) {
  for (Node* rowNode = column->up; rowNode != column; rowNode = rowNode->up) {
    for (Node* node = rowNode->left; node != rowNode; node = node->left) {
      ++node->head->size;
      node->down->up = node;
      node->up->down = node;
    }
  }
  column->left->right = column;
  column->right->left = column;
}

void Solver::record() {
  std::vector<int> solution = fixedRows_;
  solution.insert(solution.end(), current_.begin(), current_.end());
  solutions_.push_back(std::move(solution));
}

void Solver::search() {
  if (nodesUntilClockCheck_ == 0) {
    nodesUntilClockCheck_ = kClockCheckInterval;
    if (Clock::now() > deadline_) {
      timedOut_ = true;
      return;
    }
  }
  --nodesUntilClockCheck_;
  if (solutions_.size() >= maxSolutions_) {
    return;
  }
  if (root_->right == root_) {
    record();
    return;
  }

  Node* column = root_->right;
  for (Node* candidate = column->right; candidate != root_;
       candidate = candidate->right) {
    if (candidate->size < column->size) {
      column = candidate;
    }
  }

  cover(column);
  for (Node* rowNode = column->down; rowNode != column;
       rowNode = rowNode->down) {
    current_.push_back(rowNode->row);

    for (Node* node = rowNode->right; node != rowNode; node = node->right) {
      cover(node->head);
    }

    search();

    for (Node* node = rowNode->left; node != rowNode; node = node->left) {
      uncover(node->head);
    }
    current_.pop_back();

    if (timedOut_ || solutions_.size() >= maxSolutions_) {
      break;
    }
  }
  uncover(column);
}

std::vector<std::vector<int>> Solver::solve(std::size_t maxSolutions,
                                            Clock::time_point deadline) {
  solutions_.clear();
  current_.clear();
  timedOut_ = false;
  maxSolutions_ = maxSolutions;
  deadline_ = deadline;
  nodesUntilClockCheck_ = 0;

  search();

  deadline_ = Clock::time_point::max();
  maxSolutions_ = 0;
  return std::move(solutions_);
}

} // namespace dlx
