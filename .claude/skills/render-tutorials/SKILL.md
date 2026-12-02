---
name: render-tutorials
description: Re-render the cacoa quick-start tutorials (R article and Python notebook) after a change to an analysis, a plot or the tutorial text, and commit the sources with their generated outputs. Use when a change affects anything the tutorials call or show.
---

# Rendering the tutorials

CI does not run the tutorials (they take minutes and download data); it formats committed outputs. So the outputs are
rendered locally and committed with their sources.

| | edit | generated, committed with it |
|---|---|---|
| R | `r/vignettes/articles/<name>.Rmd.orig` | `<name>.Rmd` (results as Markdown, no code chunks) and `<name>_files/*.png` |
| Python | `python/docs/tutorials/make_<name>.py` | `<name>.ipynb` (executed, outputs embedded) |

## Steps

1. Install the package of this tree in R and in Python (skill `build-and-test`), plus `nbclient` and `nbconvert`.
2. Render both:

   ```sh
   bash tools/render_tutorials.sh [n_cores=4] [n_permutations=999] [names=quickstart]
   ```

   The script stops if a generated `.Rmd` still has code chunks (CI would then try to run them). The data come from the
   Zenodo record via `loadExampleData()` / `cacoa.datasets.load_example_data()`; `CACOA_DATA_URL` points both at another
   copy (e.g. `file://` of a local directory).
3. Look at every figure of both sides (`r/vignettes/articles/<name>_files/`, `python/docs/tutorials/<name>_files/`): the
   two tutorials show the same data set and should reach the same results.
4. Commit the source and the generated files together.

## Writing tutorial text

- Step by step: the default call, its result, then the key options. No code dumps; helpers belong in the package.
- Plain, short sentences that say what a result means. One line before a long calculation says what it will do.
- No `sessionInfo()` or package-version cells.
- The quick starts end with "Where to go next": a few example notebooks of cacoaAnalysis, each with what it demonstrates.
- A change to text only can be made in both the source and the generated file without re-executing; validate the notebook
  afterwards (`nbformat.validate`).
