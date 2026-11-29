# Installation

From GitHub (the clone carries the core; a C++17 compiler, CMake 3.18 and the Armadillo and Eigen headers are needed):

```sh
pip install "cacoa[anndata,de] @ git+https://github.com/kharchenkolab/cacoa#subdirectory=python"
```

`anndata` adds the AnnData entry points (`cacoa.tl`), `de` adds pydeseq2 for the differential expression per cell type.
The headers: `apt install libarmadillo-dev libeigen3-dev`, `conda install armadillo eigen`, or the include folders of
the R packages RcppArmadillo and RcppEigen (`-C cmake.define.CACOA_ARMADILLO_INCLUDE=...`,
`-C cmake.define.CACOA_EIGEN_INCLUDE=...`). Wheels on PyPI, without a compiler, come with the first release.

The tutorial data are downloaded once by `cacoa.datasets.load_example_data()` into `~/.cache/cacoa` (or `XDG_CACHE_HOME`).
