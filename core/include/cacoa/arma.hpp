// Armadillo for the core, configured as the R build configures it (BLAS and LAPACK through the host's libraries, no
// wrapper library). When RcppArmadillo.h was included before, its configuration is kept.
#ifndef CACOA_ARMA_HPP
#define CACOA_ARMA_HPP
#include <ostream>
namespace cacoa { std::ostream &hostOut(); std::ostream &hostErr(); }   // the host's console streams (parallel.h); silent by default
#ifndef ARMA_INCLUDES
#  ifndef ARMA_COUT_STREAM
#    define ARMA_COUT_STREAM cacoa::hostOut()
#  endif
#  ifndef ARMA_CERR_STREAM
#    define ARMA_CERR_STREAM cacoa::hostErr()
#  endif
#  ifndef ARMA_USE_LAPACK
#    define ARMA_USE_LAPACK
#  endif
#  ifndef ARMA_USE_BLAS
#    define ARMA_USE_BLAS
#  endif
#  ifndef ARMA_DONT_USE_WRAPPER
#    define ARMA_DONT_USE_WRAPPER
#  endif
#  define ARMA_DONT_USE_OPENMP
#  define ARMA_DONT_PRINT_FAST_MATH_WARNING
#  if !defined(ARMA_64BIT_WORD)
#    define ARMA_32BIT_WORD 1   // RcppArmadillo's word size; the core and the R binding must agree on arma::uword
#  endif
#endif
#include <armadillo>
#endif
