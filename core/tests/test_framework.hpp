// Minimal test registry and assertions for the core tests (the layout of cellAdmix-core's test framework).
#pragma once

#include <cmath>
#include <functional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace cacoa::test {
using TestFunction = std::function<void()>;
struct TestCase { std::string name; TestFunction fn; };
inline std::vector<TestCase>& registry() { static std::vector<TestCase> tests; return tests; }
struct Registrar { Registrar(std::string name, TestFunction fn) { registry().push_back(TestCase{std::move(name), std::move(fn)}); } };
inline std::string failure(const std::string& file, int line, const std::string& message) {
  std::ostringstream out; out << file << ":" << line << ": " << message; return out.str();
}
}  // namespace cacoa::test

#define CACOA_CONCAT_IMPL(a, b) a##b
#define CACOA_CONCAT(a, b) CACOA_CONCAT_IMPL(a, b)
#define TEST_CASE(name)                                                                              \
  static void CACOA_CONCAT(test_fn_, __LINE__)();                                                    \
  static ::cacoa::test::Registrar CACOA_CONCAT(test_reg_, __LINE__)(name, CACOA_CONCAT(test_fn_, __LINE__)); \
  static void CACOA_CONCAT(test_fn_, __LINE__)()
#define REQUIRE(condition)                                                                           \
  do { if (!(condition)) throw std::runtime_error(::cacoa::test::failure(__FILE__, __LINE__, std::string("Requirement failed: ") + #condition)); } while (false)
#define REQUIRE_NEAR(lhs, rhs, tol)                                                                  \
  do { const double cacoa_l = (lhs), cacoa_r = (rhs), cacoa_t = (tol);                               \
    if (!(std::fabs(cacoa_l - cacoa_r) <= cacoa_t)) { std::ostringstream m; m << "Expected " << #lhs << " ~= " << #rhs << " within " << cacoa_t << " but got " << cacoa_l << " and " << cacoa_r; \
      throw std::runtime_error(::cacoa::test::failure(__FILE__, __LINE__, m.str())); } } while (false)
#define REQUIRE_EQ(lhs, rhs) REQUIRE((lhs) == (rhs))
#define REQUIRE_THROWS(expr) \
  do { bool cacoa_thrown = false; try { (void)(expr); } catch (const std::exception&) { cacoa_thrown = true; } \
    if (!cacoa_thrown) throw std::runtime_error(::cacoa::test::failure(__FILE__, __LINE__, std::string("Expected an exception from ") + #expr)); } while (false)
