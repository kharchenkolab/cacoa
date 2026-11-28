// cacoa::lowess against R's stats::lowess() (tests/data/lowess_reference.csv, written by env/make_lowess_test_data.R: ties in x,
// heavy-tailed noise, even and odd sizes, the default delta, a given delta and no robustness iterations).
#include <cmath>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "cacoa/lowess.hpp"
#include "test_framework.hpp"

namespace {
struct Row { int set; double x, y, fit, f; int iter; double delta; };
std::vector<Row> readRows() {
  std::ifstream in(std::string(CACOA_TEST_DATA_DIR) + "/lowess_reference.csv");
  std::vector<Row> rows; std::string line; std::getline(in, line);
  while (std::getline(in, line)) {
    std::stringstream ss(line); std::string f; Row r;
    std::getline(ss, f, ','); r.set = std::stoi(f);
    std::getline(ss, f, ','); r.x = std::stod(f);
    std::getline(ss, f, ','); r.y = std::stod(f);
    std::getline(ss, f, ','); r.fit = std::stod(f);
    std::getline(ss, f, ','); r.f = std::stod(f);
    std::getline(ss, f, ','); r.iter = std::stoi(f);
    std::getline(ss, f, ','); r.delta = std::stod(f);
    rows.push_back(r);
  }
  return rows;
}
}

TEST_CASE("lowess equals R's stats::lowess on four data sets") {
  const std::vector<Row> rows = readRows();
  REQUIRE(rows.size() > 500);
  for (int set = 1; set <= 4; ++set) {
    std::vector<double> x, y, ref; double f = 0, delta = 0; int iter = 0;
    for (const Row& r : rows) if (r.set == set) { x.push_back(r.x); y.push_back(r.y); ref.push_back(r.fit); f = r.f; iter = r.iter; delta = r.delta; }
    REQUIRE(x.size() >= 50);
    const std::vector<double> fit = cacoa::lowess(x, y, f, iter, delta);
    double worst = 0;
    for (size_t i = 0; i < x.size(); ++i) worst = std::max(worst, std::fabs(fit[i] - ref[i]));
    REQUIRE(worst < 1e-10);
    // the default delta from a negative value, on shuffled input, returns the same values in the input order
    if (set == 1) {
      std::vector<double> xr(x.rbegin(), x.rend()), yr(y.rbegin(), y.rend());
      const std::vector<double> fr = cacoa::lowess(xr, yr, f, iter, -1);
      for (size_t i = 0; i < x.size(); ++i) REQUIRE_NEAR(fr[x.size() - 1 - i], ref[i], 1e-10);
    }
  }
  REQUIRE_THROWS(cacoa::lowess({0, 1, 2}, {1, 2}, 0.5, 3, 0));
}
