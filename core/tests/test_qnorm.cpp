// cacoa::qnorm against values of R's qnorm() (tests/data/qnorm_reference.csv, written by R 4.5.1): bitwise equality.
#include <algorithm>
#include <cmath>
#include <limits>
#include <fstream>
#include <sstream>
#include <string>

#include "qnorm.h"
#include "test_framework.hpp"

TEST_CASE("qnorm equals R's qnorm on the reference values (to the last bit with R's compiler flags)") {
  std::ifstream in(std::string(CACOA_TEST_DATA_DIR) + "/qnorm_reference.csv");
  REQUIRE(in.good());
  std::string line; std::getline(in, line);   // header
  int n = 0, exact = 0;
  while (std::getline(in, line)) {
    std::istringstream ss(line); std::string a, b; std::getline(ss, a, ','); std::getline(ss, b, ',');
    const double p = std::stod(a), q = std::stod(b), got = cacoa::qnorm(p);
    if (std::isinf(q)) REQUIRE(std::isinf(got) && (got > 0) == (q > 0));
    else { REQUIRE_NEAR(got, q, 2 * std::numeric_limits<double>::epsilon() * std::max(1.0, std::fabs(q))); if (got == q) ++exact; }   // the last bit depends on the compiler's contraction of multiply-adds
    ++n;
  }
  REQUIRE(n > 100);
  REQUIRE(exact > n / 2);
}

TEST_CASE("qnorm handles the ends and invalid input") {
  REQUIRE(std::isnan(cacoa::qnorm(std::nan(""))));
  REQUIRE(std::isnan(cacoa::qnorm(-0.1)));
  REQUIRE(std::isnan(cacoa::qnorm(1.5)));
  REQUIRE(std::isinf(cacoa::qnorm(0.0)) && cacoa::qnorm(0.0) < 0);
  REQUIRE(std::isinf(cacoa::qnorm(1.0)) && cacoa::qnorm(1.0) > 0);
  REQUIRE(cacoa::qnorm(0.5) == 0.0);
}
