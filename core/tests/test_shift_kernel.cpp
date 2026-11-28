// The batched shift kernel: a sane test on random pair distances, identical at any thread count.
#include <cmath>

#include "cacoa/shift_kernel.hpp"
#include "test_framework.hpp"

TEST_CASE("clusterFreeShiftBatch: p-values in (0, 1], B admissible relabelings, same result at 1 and 4 threads") {
  arma::arma_rng::set_seed(21);
  const int n = 10, B = 49, m_cells = 30;
  arma::imat pairs(n * (n - 1) / 2, 2); int r = 0; for (int a = 0; a < n; ++a) for (int b = a + 1; b < n; ++b) { pairs(r, 0) = a; pairs(r, 1) = b; ++r; }
  arma::mat Y = arma::abs(arma::randn<arma::mat>(pairs.n_rows, m_cells)) + 0.1;
  arma::mat X = arma::join_rows(arma::ones<arma::vec>(n), arma::conv_to<arma::vec>::from(arma::regspace(0, n - 1) >= n / 2)); arma::vec cvec = {0, 1};
  arma::ivec level_code(n, arma::fill::value(-1)), stratum(n, arma::fill::zeros); arma::uvec inset(n, arma::fill::ones);
  arma::imat P(n, B); for (int b = 0; b < B; ++b) P.col(b) = arma::conv_to<arma::ivec>::from(arma::randperm(n)) + 1;
  cacoa::ShiftOptions o; o.freedman_lane = false; o.bias_correct = true;
  o.n_cores = 1; const cacoa::ShiftResult r1 = cacoa::clusterFreeShiftBatch(Y, pairs, n, X, cvec, level_code, 2, stratum, inset, P, o);
  o.n_cores = 4; const cacoa::ShiftResult r4 = cacoa::clusterFreeShiftBatch(Y, pairs, n, X, cvec, level_code, 2, stratum, inset, P, o);
  REQUIRE_EQ(r1.pooled.stat.n_elem, (arma::uword)m_cells);
  int tested = 0;
  for (int k = 0; k < m_cells; ++k) {
    if (!std::isfinite(r1.pooled.stat[k])) continue;
    ++tested; REQUIRE(r1.pooled.pval[k] > 0 && r1.pooled.pval[k] <= 1); REQUIRE_EQ(r1.pooled.nperm[k], B); REQUIRE_EQ(r1.n[k], n);
    REQUIRE(r1.pooled.stat[k] == r4.pooled.stat[k]); REQUIRE(r1.pooled.pval[k] == r4.pooled.pval[k]); REQUIRE(r1.shift[k] == r4.shift[k]);
  }
  REQUIRE_EQ(tested, m_cells);
  REQUIRE_THROWS(cacoa::clusterFreeShiftBatch(Y, pairs, n + 1, X, cvec, level_code, 2, stratum, inset, P, o));
}
