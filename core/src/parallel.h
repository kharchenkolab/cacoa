// Thread pool of the core: runs independent tasks on std::thread workers. Replaces sccore's runTaskParallelFor with the
// same scheduling (an atomic counter handed out to n_cores - 1 workers plus the calling thread; serial when n_cores <= 1),
// so that results that depend on the task order are the ones of the reference build.
// The core has no R dependency: the host language registers hooks for interrupt checks and progress text.
#ifndef CACOA_PARALLEL_H
#define CACOA_PARALLEL_H

#include <functional>
#include <ostream>

namespace cacoa {

// Hooks the host sets once at load time (the R package sets them in bindings.cpp). Both may be null.
struct HostHooks {
  bool (*interrupted)() = nullptr;        // called on the master thread between tasks; true stops the loop
  void (*message)(const char *) = nullptr; // text output (progress bar); null means no output
  std::ostream *out = nullptr;            // console streams for the libraries' own messages (Armadillo); null means silent
  std::ostream *err = nullptr;
};
void setHostHooks(const HostHooks &hooks);
const HostHooks &hostHooks();
std::ostream &hostOut();   // the host's streams, or a stream that discards everything
std::ostream &hostErr();

// Runs task(i) for i in [start, end) on n_cores threads (serially when n_cores <= 1).
// Tasks must be independent; with verbose = true a progress bar is printed from the master thread through the message hook.
// An interrupt seen by the hook ends the loop and throws std::runtime_error("Interrupted by user") after the workers join.
void parallelFor(int start, int end, const std::function<void(int)> &task, int n_cores, bool verbose = false);
}

#endif
