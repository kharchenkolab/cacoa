#include "parallel.h"

#include <atomic>
#include <ostream>
#include <stdexcept>
#include <streambuf>
#include <string>
#include <thread>
#include <vector>

namespace cacoa {

namespace {
HostHooks g_hooks;

// Progress bar and interrupt state shared by the workers of one parallelFor (the layout of sccore's ThreadProgress).
class Progress {
public:
  Progress(size_t total_steps, bool verbose)
    : total_steps(total_steps), verbose(verbose && g_hooks.message != nullptr),
      master_thread_id(std::this_thread::get_id()), step(0), is_interrupted(false), n_printed(0) {
    if (this->verbose) {
      g_hooks.message("0%   10   20   30   40   50   60   70   80   90   100%\n");
      g_hooks.message("[----|----|----|----|----|----|----|----|----|----|\n");
    }
  }

  void increment() {
    ++this->step;
    if (!this->verbose || !this->isMasterThread()) return;
    const int need_printed = (int)((this->total_chars * this->step) / this->total_steps);
    if (this->n_printed < need_printed) {
      g_hooks.message(std::string(need_printed - this->n_printed, '*').c_str());
      this->n_printed = need_printed;
    }
  }

  // Only the master thread asks the host; workers see the flag it sets.
  bool isInterrupted() {
    if (this->isMasterThread() && !this->is_interrupted && g_hooks.interrupted != nullptr)
      this->is_interrupted = g_hooks.interrupted();
    return this->is_interrupted;
  }

  ~Progress() {
    const int need_printed = (int)((this->total_chars * this->step) / this->total_steps);
    if (this->verbose && this->n_printed < need_printed)
      g_hooks.message((std::string(this->total_chars - this->n_printed, '*') + "\n").c_str());
  }

private:
  bool isMasterThread() const { return std::this_thread::get_id() == this->master_thread_id; }

  const size_t total_steps;
  const bool verbose;
  const std::thread::id master_thread_id;
  const int total_chars = 51;
  std::atomic<size_t> step;
  std::atomic<bool> is_interrupted;
  int n_printed;
};
} // namespace

void setHostHooks(const HostHooks &hooks) { g_hooks = hooks; }
const HostHooks &hostHooks() { return g_hooks; }

namespace {
struct NullBuffer : std::streambuf { int overflow(int c) override { return c; } };
std::ostream &nullStream() { static NullBuffer buf; static std::ostream s(&buf); return s; }
}
std::ostream &hostOut() { return g_hooks.out ? *g_hooks.out : nullStream(); }
std::ostream &hostErr() { return g_hooks.err ? *g_hooks.err : nullStream(); }

void parallelFor(int start, int end, const std::function<void(int)> &task, int n_cores, bool verbose) {
  if (n_cores <= 1) {
    for (int i = start; i < end; ++i) task(i);
    return;
  }
  Progress p(end > start ? (size_t)(end - start) : 1, verbose);
  std::atomic<int> glob_i(start);
  auto loop = [&]() {
    while (true) {
      const int i = glob_i++;
      if (i >= end) break;
      task(i);
      p.increment();
      if (p.isInterrupted()) break;
    }
  };
  std::vector<std::thread> workers;
  workers.reserve(n_cores - 1);
  for (int t = 0; t < n_cores - 1; ++t) workers.emplace_back(loop);
  loop();
  for (auto &w : workers) w.join();
  if (p.isInterrupted()) throw std::runtime_error("Interrupted by user");
}

} // namespace cacoa
