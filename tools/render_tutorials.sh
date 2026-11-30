#!/usr/bin/env bash
# Renders the tutorials locally, so that the documentation build on CI only formats stored results (see CONTRIBUTING.md):
#   R:      r/vignettes/articles/<name>.Rmd.orig  ->  <name>.Rmd (Markdown with the printed results) + <name>_files/*.png
#   Python: python/docs/tutorials/make_<name>.py  ->  <name>.ipynb (executed, with outputs; its figures also copied to
#           <name>_files/*.png for review, not committed)
# Needs the package of this tree installed in R and in Python (with nbclient and nbconvert), and the example data (downloaded
# once from the data record; CACOA_DATA_URL points the loaders at another copy, e.g. file:///path/to/tutorial_data).
# Usage (from anywhere): bash tools/render_tutorials.sh [n_cores=4] [n_permutations=999] [names=quickstart]
# Commit the generated files together with the sources. The last line of the output is "render_tutorials: done".
set -e
here=$(cd "$(dirname "$0")/.." && pwd)
NC=${1:-4}; NP=${2:-999}; NAMES=${3:-quickstart}
for nm in ${NAMES//,/ }; do
  # R: knit the source to Markdown; the figures go to <name>_files/ (fig.path set in the source's setup chunk)
  cd "$here/r/vignettes/articles"
  rm -rf "${nm}_files"
  Rscript -e "if (capabilities('cairo')) options(bitmapType = 'cairo')
    if (nzchar(Sys.getenv('CACOA_DATA_URL'))) options(cacoa.example.data.url = Sys.getenv('CACOA_DATA_URL'))
    e <- new.env(); assign('params', list(n.cores = ${NC}L, n.permutations = ${NP}L), envir = e)
    knitr::knit('${nm}.Rmd.orig', '${nm}.Rmd', envir = e, quiet = TRUE)"
  if grep -q '^```{r' "${nm}.Rmd"; then echo "render_tutorials: ${nm}.Rmd still holds code chunks" >&2; exit 1; fi
  echo "R: ${nm}.Rmd written, $(ls ${nm}_files | wc -l) figures"
  # Python: write the notebook, execute it in place; its figures as PNG files for review
  cd "$here/python/docs/tutorials"
  python "make_${nm}.py" "$NC" "$NP"
  rm -rf "${nm}_files"
  python - "$nm" <<'PY'
import sys, time
from pathlib import Path
import nbformat
from nbclient import NotebookClient
from nbconvert import MarkdownExporter
nm = sys.argv[1]; src = Path(f"{nm}.ipynb"); nb = nbformat.read(src, as_version=4); t0 = time.time()
NotebookClient(nb, timeout=-1, kernel_name="python3", resources={"metadata": {"path": "."}}).execute(); nbformat.write(nb, src)
body, res = MarkdownExporter().from_notebook_node(nb, resources={"output_files_dir": f"{nm}_files"})
for name, data in res.get("outputs", {}).items():
    p = Path(name); p.parent.mkdir(parents=True, exist_ok=True); p.write_bytes(data)
print(f"Python: {nm}.ipynb executed in {time.time() - t0:.0f} s, {len(res.get('outputs', {}))} figures")
PY
done
echo "render_tutorials: done"
