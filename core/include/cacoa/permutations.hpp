#ifndef CACOA_PERMUTATIONS_HPP
#define CACOA_PERMUTATIONS_HPP

#include <cstdint>
#include <vector>

#include "cacoa/arma.hpp"

namespace cacoa {
// A small portable generator (PCG32, O'Neill 2014): the same seed gives the same draws in every host language and on every
// platform. Random draws of the core use it; the hosts never draw for the core.
class Rng {
public:
  explicit Rng(uint64_t seed, uint64_t stream = 54u);
  uint32_t next();                       // 32 uniform bits
  uint32_t below(uint32_t n);            // uniform integer in [0, n) without modulo bias (rejection)
  void shuffle(std::vector<int> &v);     // Fisher-Yates
private:
  uint64_t state_, inc_;
};

// The relabeling plan as integer codes (the host decides the plan from the model and the sample table, R: permutationPlan()):
// in_set: whether the sample takes part; stratum: exchange cell per sample (0-based); label: label code per sample (distinct
// arrangements are counted per label); unit: 0 for a sample exchanged on its own, otherwise the 1-based index of the level it
// belongs to (whole-level exchange); slot: the position by which the samples of two levels are matched; unit_key: per unit (1-based
// index) its label code, for the enumeration of whole-level cells.
struct PlanCodes {
  std::vector<int> in_set, stratum, label, unit, slot, unit_key;
};

// B random relabelings: n x B matrix of 0-based sample indices, column b being p such that sample i takes the labels of
// sample p[i] (the permuted design is X[p, ]); identity outside the permuted set. Plain cells: a uniform permutation of the
// cell; cells of whole levels: a uniform permutation of the levels, the j-th sample of a level onto the j-th sample of its image
// (members ordered by slot, then position), as R's drawPermutations().
arma::umat drawPermutations(const PlanCodes &plan, int B, uint64_t seed);

// All distinct relabelings (the product over cells of the distinct arrangements of the cell's labels, or of its unit labels
// for whole-level cells), one per column; the identity is among them.
arma::umat enumeratePermutations(const PlanCodes &plan);

// The number of distinct relabelings of a plan, as a logarithm (sum over cells of log multinomial coefficients).
double logDistinctPermutations(const PlanCodes &plan);

// Label-free draws of the maps, shared by R and Python so that the neighborhoods and the kernel probes are the same in both:
// a uniformly random order of 0..n-1 (the order in which candidate centers are taken, the subset of units of the noise fit) and
// random signs +-1 (the probe vectors of the heat kernel). Own streams of the generator, so that they do not interfere with the
// relabelings drawn from the same seed.
std::vector<int> randomOrder(int n, uint64_t seed);
std::vector<int> randomSigns(int n, uint64_t seed);
}

#endif
