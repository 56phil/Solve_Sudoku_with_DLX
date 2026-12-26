#include "dlx.hpp"

#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <chrono>
#include <cstddef>
#include <vector>

namespace {

bool contains(const std::vector<std::vector<int>>& solutions,
              const std::vector<int>& wanted) {
  return std::find(solutions.begin(), solutions.end(), wanted) !=
         solutions.end();
}

} // namespace

TEST_CASE("a single cover is found", "[dlx]") {
  dlx::Solver solver(2);
  const int first = solver.addRow({0});
  const int second = solver.addRow({1});

  const std::vector<std::vector<int>> solutions = solver.solve();
  REQUIRE(solutions.size() == 1);
  CHECK(solutions.front() == std::vector<int>{first, second});
}

TEST_CASE("a column with no rows has no cover", "[dlx]") {
  dlx::Solver solver(2);
  solver.addRow({0});
  solver.addRow({0});

  CHECK(solver.solve().empty());
  CHECK_FALSE(solver.timedOut());
}

TEST_CASE("every exact cover is enumerated", "[dlx]") {
  dlx::Solver solver(3);
  const int r0 = solver.addRow({0});
  const int r1 = solver.addRow({1});
  const int r2 = solver.addRow({2});
  const int r3 = solver.addRow({0, 1, 2});

  const std::vector<std::vector<int>> solutions = solver.solve();
  REQUIRE(solutions.size() == 2);
  CHECK(contains(solutions, {r0, r1, r2}));
  CHECK(contains(solutions, {r3}));
}

TEST_CASE("overlapping rows are not combined", "[dlx]") {
  dlx::Solver solver(4);
  const int a = solver.addRow({0, 1});
  const int b = solver.addRow({2, 3});
  const int c = solver.addRow({0, 2});
  const int d = solver.addRow({1, 3});
  const int e = solver.addRow({0, 3});
  const int f = solver.addRow({1, 2});

  const std::vector<std::vector<int>> solutions = solver.solve();
  REQUIRE(solutions.size() == 3);
  CHECK(contains(solutions, {a, b}));
  CHECK(contains(solutions, {c, d}));
  CHECK(contains(solutions, {e, f}));
}

TEST_CASE("fixRow forces a row into the cover", "[dlx]") {
  dlx::Solver solver(3);
  const int r0 = solver.addRow({0});
  const int r1 = solver.addRow({1});
  const int r2 = solver.addRow({2});
  solver.addRow({0, 1, 2});

  solver.fixRow(r0);

  const std::vector<std::vector<int>> solutions = solver.solve();
  REQUIRE(solutions.size() == 1);
  CHECK(solutions.front() == std::vector<int>{r0, r1, r2});
}

TEST_CASE("an empty universe has one empty cover", "[dlx]") {
  dlx::Solver solver(0);
  const std::vector<std::vector<int>> solutions = solver.solve();
  REQUIRE(solutions.size() == 1);
  CHECK(solutions.front().empty());
}

TEST_CASE("a solution limit stops the search", "[dlx]") {
  dlx::Solver solver(3);
  solver.addRow({0});
  solver.addRow({1});
  solver.addRow({2});
  solver.addRow({0, 1, 2});

  CHECK(solver.solve(1).size() == 1);
}

TEST_CASE("a passed deadline stops the search", "[dlx]") {
  dlx::Solver solver(2);
  solver.addRow({0, 1});

  const auto past = dlx::Solver::Clock::now() - std::chrono::seconds(1);
  CHECK(solver.solve(static_cast<std::size_t>(-1), past).empty());
  CHECK(solver.timedOut());
}
