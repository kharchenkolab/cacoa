// R side of the core's host hooks: interrupt checks and text output go through R.
#include <Rcpp.h>
#include <R_ext/Utils.h>

#include "parallel.h"

namespace {
void checkInterruptFn(void *) { R_CheckUserInterrupt(); }
// True when the user interrupted R; R_ToplevelExec keeps the longjmp of the interrupt away from the C++ frames.
bool rInterrupted() { return R_ToplevelExec(checkInterruptFn, nullptr) == FALSE; }
void rMessage(const char *text) { Rcpp::Rcout << text << std::flush; }

struct HookInstaller {
  HookInstaller() { cacoa::setHostHooks(cacoa::HostHooks{&rInterrupted, &rMessage}); }
} hook_installer;
}
