# The cacoa core: a C++ library with no dependency on R or Python. Needs Armadillo and Eigen headers, BLAS and LAPACK.
# The R package compiles the same sources through r/src/Makevars (with RcppArmadillo's and RcppEigen's headers); point
# CACOA_ARMADILLO_INCLUDE / CACOA_EIGEN_INCLUDE at those directories to test with the headers of the R build.
cmake_minimum_required(VERSION 3.16)
project(cacoa_core LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if (NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()
# the optimization flags of the R build (R's Makeconf on this platform: -O2 -ftree-vectorize -march=native), so that the
# compiled numerics are the same as in the R package; CACOA_NATIVE=OFF drops -march=native for a portable binary
option(CACOA_NATIVE "compile for the build machine (-march=native), as R does" ON)
set(CMAKE_CXX_FLAGS_RELEASE "-O2 -ftree-vectorize -DNDEBUG")
if (CACOA_NATIVE)
  string(APPEND CMAKE_CXX_FLAGS_RELEASE " -march=native")
endif()

set(CACOA_ARMADILLO_INCLUDE "" CACHE PATH "directory holding <armadillo> (default: find_package(Armadillo))")
set(CACOA_EIGEN_INCLUDE "" CACHE PATH "directory holding <Eigen/Dense> (default: find_package(Eigen3))")

if (CACOA_ARMADILLO_INCLUDE)
  set(CACOA_ARMA_INC ${CACOA_ARMADILLO_INCLUDE})
else()
  find_package(Armadillo REQUIRED)
  set(CACOA_ARMA_INC ${ARMADILLO_INCLUDE_DIRS})
endif()
if (CACOA_EIGEN_INCLUDE)
  set(CACOA_EIGEN_INC ${CACOA_EIGEN_INCLUDE})
else()
  find_package(Eigen3 REQUIRED)
  set(CACOA_EIGEN_INC ${EIGEN3_INCLUDE_DIR})
endif()
find_package(BLAS REQUIRED)
find_package(LAPACK REQUIRED)
find_package(Threads REQUIRED)

add_library(cacoa_core
  src/cluster_free.cpp
  src/cluster_free_shift_kernel.cpp
  src/expression_shifts.cpp
  src/heat_smooth.cpp
  src/lm_fit.cpp
  src/local_fit.cpp
  src/lowess.cpp
  src/neighbourhoods.cpp
  src/parallel.cpp
  src/perm_stats.cpp
  src/permutations.cpp
  src/pooled_stats.cpp
  src/pseudobulk.cpp
  src/random_intercept.cpp
  src/sample_distances.cpp
  src/utils.cpp
)
target_include_directories(cacoa_core PUBLIC include ${CACOA_ARMA_INC} ${CACOA_EIGEN_INC} PRIVATE src)
target_compile_options(cacoa_core PUBLIC -fno-math-errno)   # as the R build (Makevars)
target_link_libraries(cacoa_core PUBLIC ${LAPACK_LIBRARIES} ${BLAS_LIBRARIES} Threads::Threads)

add_executable(cacoa_core_tests
  tests/test_main.cpp
  tests/test_qnorm.cpp
  tests/test_parallel.cpp
  tests/test_pooled_stats.cpp
  tests/test_neighbourhoods.cpp
  tests/test_smooth.cpp
  tests/test_local_fit.cpp
  tests/test_lowess.cpp
  tests/test_perm_stats.cpp
  tests/test_lm_fit.cpp
  tests/test_shift_kernel.cpp
  tests/test_random_intercept.cpp
  tests/test_pseudobulk.cpp
  tests/test_permutations.cpp
  tests/test_sample_distances.cpp
)
target_include_directories(cacoa_core_tests PRIVATE src)
target_compile_definitions(cacoa_core_tests PRIVATE CACOA_TEST_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/tests/data")
target_link_libraries(cacoa_core_tests PRIVATE cacoa_core)
# the directories of the BLAS/LAPACK libraries as run path of the test binary (module-provided libraries are not on LD_LIBRARY_PATH)
set(CACOA_RPATH "")
foreach(lib ${BLAS_LIBRARIES} ${LAPACK_LIBRARIES})
  if (IS_ABSOLUTE "${lib}")
    get_filename_component(cacoa_lib_dir "${lib}" DIRECTORY)
    list(APPEND CACOA_RPATH "${cacoa_lib_dir}")
  endif()
endforeach()
list(REMOVE_DUPLICATES CACOA_RPATH)
set_target_properties(cacoa_core_tests PROPERTIES BUILD_RPATH "${CACOA_RPATH}")

enable_testing()
add_test(NAME cacoa_core_tests COMMAND cacoa_core_tests)
