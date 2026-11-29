#!/usr/bin/env bash
# Downloads the Armadillo and Eigen headers the core needs into a folder (for builds without system packages: wheels in
# cibuildwheel, CI without apt) and prints the two CMake defines. Usage: bash tools/fetch_headers.sh [dir=build/headers]
# Versions: Armadillo 14.x (Apache-2.0), Eigen 3.4.0 (MPL-2.0); both header-only for our use.
set -e
DIR=${1:-build/headers}; mkdir -p "$DIR"; cd "$DIR"
ARMA=14.4.3; EIGEN=3.4.0
if [ ! -d armadillo/include ]; then   # the release tarballs live on SourceForge (the GitLab archive URLs refuse scripted downloads)
  curl -sSL -o armadillo.tar.xz "https://sourceforge.net/projects/arma/files/armadillo-${ARMA}.tar.xz/download"
  tar xJf armadillo.tar.xz && ln -sfn "armadillo-${ARMA}" armadillo
fi
if [ ! -d eigen/Eigen ]; then
  curl -sSL -o eigen.tar.gz "https://gitlab.com/libeigen/eigen/-/archive/${EIGEN}/eigen-${EIGEN}.tar.gz"
  tar xzf eigen.tar.gz && ln -sfn "eigen-${EIGEN}" eigen
fi
echo "-DCACOA_ARMADILLO_INCLUDE=$PWD/armadillo/include -DCACOA_EIGEN_INCLUDE=$PWD/eigen"
