#include "cacoa/permutations.hpp"

#include <algorithm>
#include <functional>
#include <cmath>
#include <map>
#include <numeric>

#include "cacoa/types.hpp"

namespace cacoa {

Rng::Rng(uint64_t seed, uint64_t stream) : state_(0u), inc_((stream << 1u) | 1u) { next(); state_ += seed; next(); }
uint32_t Rng::next() {
  const uint64_t old = state_;
  state_ = old * 6364136223846793005ULL + inc_;
  const uint32_t xorshifted = (uint32_t)(((old >> 18u) ^ old) >> 27u), rot = (uint32_t)(old >> 59u);
  return (xorshifted >> rot) | (xorshifted << ((-rot) & 31u));
}
uint32_t Rng::below(uint32_t n) {
  if (n <= 1) return 0;
  const uint32_t threshold = (uint32_t)(-n) % n;   // 2^32 mod n: reject the values of the incomplete block
  for (;;) { const uint32_t r = next(); if (r >= threshold) return r % n; }
}
void Rng::shuffle(std::vector<int> &v) { for (size_t i = v.size(); i > 1; --i) std::swap(v[i - 1], v[below((uint32_t)i)]); }

namespace {
struct Cell { std::vector<int> idx; bool whole = false; std::vector<std::vector<int>> members; };   // members: per unit, ordered by (slot, index)

std::vector<Cell> cells(const PlanCodes &plan) {
  const size_t n = plan.in_set.size();
  require(plan.stratum.size() == n && plan.label.size() == n, "the plan codes must have one entry per sample");
  const bool has_unit = plan.unit.size() == n, has_slot = plan.slot.size() == n;
  std::map<int, std::vector<int>> by_stratum;
  for (size_t i = 0; i < n; ++i) if (plan.in_set[i]) by_stratum[plan.stratum[i]].push_back((int)i);
  std::vector<Cell> out;
  for (auto &kv : by_stratum) {
    if (kv.second.size() < 2) continue;
    Cell c; c.idx = kv.second; c.whole = has_unit && plan.unit[c.idx[0]] > 0;
    if (c.whole) {
      std::map<int, std::vector<int>> mem;
      for (int i : c.idx) { require(plan.unit[i] > 0, "a cell of whole levels holds a sample without a unit"); mem[plan.unit[i]].push_back(i); }
      for (auto &m : mem) {
        std::vector<int> ix = m.second;
        std::sort(ix.begin(), ix.end(), [&](int a, int b) { const int sa = has_slot ? plan.slot[a] : 0, sb = has_slot ? plan.slot[b] : 0; return sa != sb ? sa < sb : a < b; });
        c.members.push_back(ix);
      }
    }
    out.push_back(c);
  }
  return out;
}

// p[src[i]] = img[i] for the units moved by `perm` (unit k takes the samples of unit perm[k])
void moveUnits(const Cell &c, const std::vector<int> &perm, arma::uword *col) {
  std::vector<int> src, img;
  for (const auto &m : c.members) src.insert(src.end(), m.begin(), m.end());
  for (int k : perm) img.insert(img.end(), c.members[k].begin(), c.members[k].end());
  require(src.size() == img.size(), "levels of different sizes cannot be exchanged as wholes");
  for (size_t i = 0; i < src.size(); ++i) col[src[i]] = (arma::uword)img[i];
}

// every distinct arrangement of a label sequence, as index vectors p with labels[p] the arrangement (R: distinctLabelPermutations())
std::vector<std::vector<int>> distinctArrangements(const std::vector<int> &labels) {
  std::map<int, int> remaining; for (int l : labels) ++remaining[l];
  std::vector<std::vector<int>> arrangements;
  std::vector<int> cur;
  std::function<void()> rec = [&]() {
    bool any = false;
    for (auto &kv : remaining) {
      if (kv.second == 0) continue;
      any = true; --kv.second; cur.push_back(kv.first); rec(); cur.pop_back(); ++kv.second;
    }
    if (!any) arrangements.push_back(cur);
  };
  rec();
  std::map<int, std::vector<int>> pos; for (size_t i = 0; i < labels.size(); ++i) pos[labels[i]].push_back((int)i);
  std::vector<std::vector<int>> out;
  for (const auto &arr : arrangements) {
    std::map<int, int> used; std::vector<int> p(labels.size());
    for (size_t i = 0; i < arr.size(); ++i) p[i] = pos[arr[i]][used[arr[i]]++];
    out.push_back(p);
  }
  return out;
}
} // namespace

arma::umat drawPermutations(const PlanCodes &plan, int B, uint64_t seed) {
  const size_t n = plan.in_set.size(); const std::vector<Cell> cs = cells(plan);
  arma::umat P(n, std::max(B, 0));
  Rng rng(seed);
  for (int b = 0; b < B; ++b) {
    arma::uword *col = P.colptr(b); for (size_t i = 0; i < n; ++i) col[i] = i;
    for (const Cell &c : cs) {
      if (c.whole) { std::vector<int> perm(c.members.size()); std::iota(perm.begin(), perm.end(), 0); rng.shuffle(perm); moveUnits(c, perm, col); }
      else { std::vector<int> perm(c.idx.size()); std::iota(perm.begin(), perm.end(), 0); rng.shuffle(perm); for (size_t t = 0; t < perm.size(); ++t) col[c.idx[t]] = (arma::uword)c.idx[perm[t]]; }
    }
  }
  return P;
}

arma::umat enumeratePermutations(const PlanCodes &plan) {
  const size_t n = plan.in_set.size(); const std::vector<Cell> cs = cells(plan);
  std::vector<std::vector<std::vector<int>>> per_cell;
  size_t total = 1;
  for (const Cell &c : cs) {
    std::vector<int> labels;
    if (c.whole) { for (const auto &m : c.members) { require((size_t)plan.unit[m[0]] <= plan.unit_key.size(), "unit_key must have one entry per unit"); labels.push_back(plan.unit_key[plan.unit[m[0]] - 1]); } }
    else for (int i : c.idx) labels.push_back(plan.label[i]);
    per_cell.push_back(distinctArrangements(labels));
    total *= per_cell.back().size();
    require(total <= 5000000, "too many distinct relabelings to enumerate");
  }
  arma::umat P(n, total);
  std::vector<size_t> pick(cs.size(), 0);
  for (size_t b = 0; b < total; ++b) {
    arma::uword *col = P.colptr(b); for (size_t i = 0; i < n; ++i) col[i] = i;
    for (size_t k = 0; k < cs.size(); ++k) {
      const std::vector<int> &p = per_cell[k][pick[k]];
      if (cs[k].whole) moveUnits(cs[k], p, col); else for (size_t t = 0; t < p.size(); ++t) col[cs[k].idx[t]] = (arma::uword)cs[k].idx[p[t]];
    }
    for (size_t k = 0; k < cs.size(); ++k) { if (++pick[k] < per_cell[k].size()) break; pick[k] = 0; }   // the grid of expand.grid: the first cell varies fastest
  }
  return P;
}

double logDistinctPermutations(const PlanCodes &plan) {
  double out = 0.0;
  for (const Cell &c : cells(plan)) {
    std::map<int, int> counts; size_t m = 0;
    if (c.whole) { for (const auto &mem : c.members) ++counts[plan.unit_key[plan.unit[mem[0]] - 1]]; m = c.members.size(); }
    else { for (int i : c.idx) ++counts[plan.label[i]]; m = c.idx.size(); }
    out += std::lgamma((double)m + 1.0);
    for (auto &kv : counts) out -= std::lgamma((double)kv.second + 1.0);
  }
  return out;
}

} // namespace cacoa

namespace cacoa {
std::vector<int> randomOrder(int n, uint64_t seed) {
  require(n >= 0, "randomOrder: n must be non-negative");
  std::vector<int> v(n); for (int i = 0; i < n; ++i) v[i] = i;
  Rng rng(seed, 55u); rng.shuffle(v); return v;
}
std::vector<int> randomSigns(int n, uint64_t seed) {
  require(n >= 0, "randomSigns: n must be non-negative");
  std::vector<int> v(n); Rng rng(seed, 56u);
  for (int i = 0; i < n; ++i) v[i] = (rng.next() & 1u) ? 1 : -1;
  return v;
}
}  // namespace cacoa
