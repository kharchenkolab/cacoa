// Pseudobulk sums over a toy count matrix, in both layouts.
#include <vector>

#include "cacoa/pseudobulk.hpp"
#include "test_framework.hpp"

TEST_CASE("pseudobulkSums: sums, detection counts, library sizes and cell counts, genes x cells and cells x genes alike") {
  // 4 cells x 3 genes, dense values (0 where absent): cell0 (s0,t0): 2 0 1; cell1 (s0,t1): 0 3 0; cell2 (s1,t0): 1 1 0; cell3 (s1, no type): 4 0 0
  // genes x cells CSC: columns are cells
  std::vector<int> indptr = {0, 2, 3, 5, 6}, indices = {0, 2, 1, 0, 1, 0}; std::vector<double> values = {2, 1, 3, 1, 1, 4};
  cacoa::CscView gxc; gxc.nrow = 3; gxc.ncol = 4; gxc.indptr = indptr.data(); gxc.indices = indices.data(); gxc.values = values.data();
  const std::vector<int> sample = {0, 0, 1, 1}, type = {0, 1, 0, -1};
  const cacoa::PseudobulkSums r = cacoa::pseudobulkSums(gxc, false, sample, type, 2, 2);
  REQUIRE_NEAR(r.sums(0, 0), 2, 0); REQUIRE_NEAR(r.sums(2, 0), 1, 0);          // (t0, s0): cell0
  REQUIRE_NEAR(r.sums(1, 1), 3, 0);                                            // (t1, s0): cell1
  REQUIRE_NEAR(r.sums(0, 2), 1, 0); REQUIRE_NEAR(r.sums(1, 2), 1, 0);          // (t0, s1): cell2
  REQUIRE_NEAR(r.sums(0, 3), 0, 0);                                            // (t1, s1): none
  REQUIRE_NEAR(r.det_sample(0, 1), 2, 0); REQUIRE_NEAR(r.det_type(0, 0), 2, 0); REQUIRE_NEAR(r.det_type(0, 1), 0, 0);
  REQUIRE_NEAR(r.lib[3], 4, 0); REQUIRE_NEAR(r.ncells(0, 1), 1, 0); REQUIRE_NEAR(r.N(0, 0), 3, 0); REQUIRE_NEAR(r.n_sample[1], 2, 0);
  // the same matrix as cells x genes CSC (columns are genes): gene0 cells 0,2,3; gene1 cells 1,2; gene2 cell 0
  std::vector<int> ip2 = {0, 3, 5, 6}, ix2 = {0, 2, 3, 1, 2, 0}; std::vector<double> v2 = {2, 1, 4, 3, 1, 1};
  cacoa::CscView cxg; cxg.nrow = 4; cxg.ncol = 3; cxg.indptr = ip2.data(); cxg.indices = ix2.data(); cxg.values = v2.data();
  const cacoa::PseudobulkSums q = cacoa::pseudobulkSums(cxg, true, sample, type, 2, 2);
  REQUIRE(arma::approx_equal(q.sums, r.sums, "absdiff", 0.0)); REQUIRE(arma::approx_equal(q.det_sample, r.det_sample, "absdiff", 0.0));
  REQUIRE(arma::approx_equal(q.lib, r.lib, "absdiff", 0.0)); REQUIRE(arma::approx_equal(q.N, r.N, "absdiff", 0.0));
  REQUIRE_THROWS(cacoa::pseudobulkSums(gxc, false, sample, type, 1, 2));
}
