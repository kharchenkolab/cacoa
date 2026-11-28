// The thread pool: every index once, the same result at any thread count, the interrupt hook ends the loop.
#include <atomic>
#include <numeric>
#include <stdexcept>
#include <vector>

#include "parallel.h"
#include "test_framework.hpp"

TEST_CASE("parallelFor runs every index exactly once at 1, 3 and 8 threads") {
  for (int n_cores : {1, 3, 8}) {
    std::vector<int> hits(1000, 0);
    cacoa::parallelFor(0, 1000, [&](int i) { hits[i] += 1; }, n_cores);
    REQUIRE_EQ(std::accumulate(hits.begin(), hits.end(), 0), 1000);
    for (int h : hits) REQUIRE_EQ(h, 1);
  }
  std::vector<int> none(5, 0);
  cacoa::parallelFor(3, 3, [&](int i) { none[i] = 1; }, 4);   // empty range
  REQUIRE_EQ(std::accumulate(none.begin(), none.end(), 0), 0);
}

static bool interrupt_now() { return true; }
static int messages = 0;
static void count_message(const char*) { ++messages; }

TEST_CASE("the interrupt hook stops the loop with an error; the message hook receives the progress text") {
  cacoa::setHostHooks(cacoa::HostHooks{&interrupt_now, &count_message});
  std::atomic<int> done(0);
  REQUIRE_THROWS(cacoa::parallelFor(0, 100000, [&](int) { ++done; }, 4, true));
  REQUIRE(done < 100000);
  REQUIRE(messages > 0);
  cacoa::setHostHooks(cacoa::HostHooks{});
  int ok = 0; cacoa::parallelFor(0, 10, [&](int) { ++ok; }, 1); REQUIRE_EQ(ok, 10);
}
