# Contributing to cacoa

The repository holds three parts: the C++ core (`core/`), the R package (`r/`) and the Python package (`python/`). Both
packages call the same core. Code style of the R package: [r/CONTRIBUTING.md](r/CONTRIBUTING.md).

## What CI runs

| Workflow | When | What |
|---|---|---|
| `ci.yml` | pushes to `main` and `lm2`, pull requests | core tests (CMake); `R CMD check` of the self-contained tarball, then the R tests; the Python build and pytest |
| `docs.yml` | pushes to `main` and `lm2` | pkgdown (R) and Sphinx (Python) sites, deployed to GitHub Pages; fails when a link of the landing page (`docs/index.html`) has no page in the build |
| `wheels.yml` | tags `v*` | wheels and sdist, published to PyPI |

The R tarball is made self-contained by `tools/sync_core.sh` (it copies the core into `r/src/core`, never committed).

## Tutorials are rendered locally, not on CI

Running the tutorials takes many minutes and downloads the example data, so the docs build on CI does not run them. It only
formats results that are committed with the sources:

| | Source (edit this) | Generated (commit this too) |
|---|---|---|
| R | `r/vignettes/articles/<name>.Rmd.orig` | `<name>.Rmd` (Markdown with the printed results, no code chunks) and `<name>_files/*.png` |
| Python | `python/docs/tutorials/make_<name>.py` | `<name>.ipynb` (executed, with its outputs; Sphinx has execution turned off) |

After changing a tutorial, or any analysis or plot it uses, render both sides and commit the source and the generated files
together:

```sh
bash tools/render_tutorials.sh [n_cores=4] [n_permutations=999] [names=quickstart]
```

It needs the package of this tree installed in R and in Python (with `nbclient` and `nbconvert`). The script stops if a
generated `.Rmd` still holds code chunks, which would make CI run them. The Python figures are also written to
`python/docs/tutorials/<name>_files/` for review; they are not committed (the notebook embeds them). Check the figures of
both sides before committing: the two tutorials are meant to show the same results.

## Example data

The tutorials load thinned subsets of published cohorts with `loadExampleData()` (R) and
`cacoa.datasets.load_example_data()` (Python). Both download from the Zenodo data record
([10.5281/zenodo.24677086](https://doi.org/10.5281/zenodo.24677086)) and cache the files. New data go into a new version of
the record, with the original study's authors as creators; then update the default URL in `r/R/example_data.R` and
`python/cacoa/datasets.py`. The R option `cacoa.example.data.url` and the environment variable `CACOA_DATA_URL` (Python;
`tools/render_tutorials.sh` passes it to R as well) point the loaders at another copy, such as a local `file://` directory.
