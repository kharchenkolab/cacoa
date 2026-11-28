// Draws and enumerations from plan codes: within cells, identity outside the set, whole levels moved as wholes, seed reproducible.
#include <algorithm>
#include <set>
#include <vector>

#include "cacoa/permutations.hpp"
#include "test_framework.hpp"

TEST_CASE("drawPermutations: within strata, identity outside the set, reproducible by seed, the generator is portable") {
  cacoa::PlanCodes plan;
  plan.in_set = {1, 1, 1, 1, 1, 1, 0, 1}; plan.stratum = {0, 0, 0, 1, 1, 1, 0, 2}; plan.label = {0, 1, 1, 0, 0, 1, 0, 1};
  const arma::umat P = cacoa::drawPermutations(plan, 50, 7);
  REQUIRE_EQ(P.n_rows, 8u); REQUIRE_EQ(P.n_cols, 50u);
  for (arma::uword b = 0; b < 50; ++b) {
    REQUIRE_EQ(P(6, b), 6u); REQUIRE_EQ(P(7, b), 7u);                                      // not in the set; a cell of one sample
    std::set<arma::uword> s1 = {P(0, b), P(1, b), P(2, b)}, s2 = {P(3, b), P(4, b), P(5, b)};
    REQUIRE((s1 == std::set<arma::uword>{0, 1, 2})); REQUIRE((s2 == std::set<arma::uword>{3, 4, 5}));
  }
  const arma::umat Q = cacoa::drawPermutations(plan, 50, 7); REQUIRE(arma::all(arma::vectorise(P == Q)));
  const arma::umat R = cacoa::drawPermutations(plan, 50, 8); REQUIRE(!arma::all(arma::vectorise(P == R)));
  cacoa::Rng g(42); const uint32_t first = g.next();                                        // PCG32 reference value for seed 42, stream 54
  REQUIRE_EQ(first, 2707161783u);
}

TEST_CASE("whole levels: the levels of a cell are exchanged as wholes, members matched by slot") {
  cacoa::PlanCodes plan;                       // two levels (units 1, 2) of two samples each in one cell, plus a plain cell of two
  plan.in_set = {1, 1, 1, 1, 1, 1}; plan.stratum = {0, 0, 0, 0, 1, 1}; plan.label = {0, 0, 1, 1, 0, 1};
  plan.unit = {1, 1, 2, 2, 0, 0}; plan.slot = {1, 2, 2, 1, 0, 0}; plan.unit_key = {0, 1};
  const arma::umat P = cacoa::drawPermutations(plan, 40, 3);
  bool swapped = false;
  for (arma::uword b = 0; b < 40; ++b) {
    if (P(0, b) == 0) { REQUIRE_EQ(P(1, b), 1u); REQUIRE_EQ(P(2, b), 2u); REQUIRE_EQ(P(3, b), 3u); }
    else { swapped = true; REQUIRE_EQ(P(0, b), 3u); REQUIRE_EQ(P(1, b), 2u); REQUIRE_EQ(P(2, b), 1u); REQUIRE_EQ(P(3, b), 0u); }   // slot 1 of unit 1 (sample 0) takes slot 1 of unit 2 (sample 3)
  }
  REQUIRE(swapped);
  const arma::umat E = cacoa::enumeratePermutations(plan);
  REQUIRE_EQ(E.n_cols, 4u);                    // 2 arrangements of the units x 2 of the plain cell
  REQUIRE_NEAR(cacoa::logDistinctPermutations(plan), std::log(4.0), 1e-12);
  bool identity = false; for (arma::uword b = 0; b < E.n_cols; ++b) if (arma::all(E.col(b) == arma::regspace<arma::uvec>(0, 5))) identity = true;
  REQUIRE(identity);
}

TEST_CASE("enumeratePermutations: distinct arrangements of the labels, one per column") {
  cacoa::PlanCodes plan; plan.in_set = {1, 1, 1, 1}; plan.stratum = {0, 0, 0, 0}; plan.label = {0, 0, 1, 1};
  const arma::umat E = cacoa::enumeratePermutations(plan);
  REQUIRE_EQ(E.n_cols, 6u);
  std::set<std::vector<int>> seen;
  for (arma::uword b = 0; b < 6; ++b) { std::vector<int> arr; for (int i = 0; i < 4; ++i) arr.push_back(plan.label[E(i, b)]); seen.insert(arr); }
  REQUIRE_EQ(seen.size(), 6u);
  REQUIRE_NEAR(cacoa::logDistinctPermutations(plan), std::log(6.0), 1e-12);
}

TEST_CASE("randomOrder is a permutation and randomSigns are signs, both fixed by the seed") {
  const std::vector<int> a = cacoa::randomOrder(100, 3), b = cacoa::randomOrder(100, 3), c = cacoa::randomOrder(100, 4);
  REQUIRE(a == b); REQUIRE(a != c);
  std::vector<int> s = a; std::sort(s.begin(), s.end()); for (int i = 0; i < 100; ++i) REQUIRE_EQ(s[i], i);
  const std::vector<int> g = cacoa::randomSigns(1000, 7); int plus = 0; for (int v : g) { REQUIRE(v == 1 || v == -1); plus += v == 1; }
  REQUIRE(plus > 400 && plus < 600);
  REQUIRE(cacoa::randomSigns(1000, 7) == g); REQUIRE(cacoa::randomSigns(1000, 8) != g);
  REQUIRE_THROWS(cacoa::randomOrder(-1, 1));
}
