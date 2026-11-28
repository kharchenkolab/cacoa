// The local quadratic smoother against R's loess with the exact surface (tests/data/loess_direct.csv, written by
// env/make_loess_test_data.R: three data sets with prior weights, an odd size and ties in x, evaluated on a clamped grid).
#include <cmath>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "cacoa/local_fit.hpp"
#include "test_framework.hpp"

namespace {
struct Row { int set; std::string kind; double x, y, w, span; };
std::vector<Row> readRows() {
  std::ifstream in(std::string(CACOA_TEST_DATA_DIR) + "/loess_direct.csv");
  std::vector<Row> rows; std::string line; std::getline(in, line);   // header
  while (std::getline(in, line)) {
    std::stringstream ss(line); std::string f; Row r;
    std::getline(ss, f, ','); r.set = std::stoi(f);
    std::getline(ss, f, ','); r.kind = f; r.kind.erase(0, r.kind.find_first_not_of(' '));
    std::getline(ss, f, ','); r.x = std::stod(f);
    std::getline(ss, f, ','); r.y = std::stod(f);
    std::getline(ss, f, ','); r.w = (f.find("NA") != std::string::npos) ? 0.0 : std::stod(f);
    std::getline(ss, f, ','); r.span = std::stod(f);
    rows.push_back(r);
  }
  return rows;
}
}

TEST_CASE("localQuadraticFit equals R's loess(degree = 2, surface = 'direct') on three data sets") {
  const std::vector<Row> rows = readRows();
  REQUIRE(rows.size() > 100);
  for (int set = 1; set <= 3; ++set) {
    std::vector<double> x, y, w, xo, yo; double span = 0;
    for (const Row& r : rows) {
      if (r.set != set) continue;
      span = r.span;
      if (r.kind == "data") { x.push_back(r.x); y.push_back(r.y); w.push_back(r.w); } else { xo.push_back(r.x); yo.push_back(r.y); }
    }
    REQUIRE(x.size() >= 25 && xo.size() == 121);
    const std::vector<double> fit = cacoa::localQuadraticFit(x, y, w, span, xo);
    double worst = 0;
    for (size_t k = 0; k < xo.size(); ++k) worst = std::max(worst, std::fabs(fit[k] - yo[k]) / std::max(1e-3, std::fabs(yo[k])));
    REQUIRE(worst < 1e-9);
  }
  REQUIRE_THROWS(cacoa::localQuadraticFit({0, 1, 2}, {1, 2, 3}, {1, 1, 1}, 1.5, {0.5}));
}
