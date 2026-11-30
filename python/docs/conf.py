# Sphinx configuration of the cacoa Python documentation (MyST-NB for the notebooks, autodoc for the API, the furo theme).
import importlib.metadata

project = "cacoa"
author = "Kharchenko lab"
try:
    release = importlib.metadata.version("cacoa")
except importlib.metadata.PackageNotFoundError:
    release = "dev"
extensions = ["myst_nb", "sphinx.ext.autodoc", "sphinx.ext.autosummary", "sphinx.ext.napoleon", "sphinx.ext.intersphinx"]
myst_enable_extensions = ["colon_fence", "deflist"]
nb_execution_mode = "off"          # the notebooks are committed with their outputs (executed on the cluster, not at the docs build)
autosummary_generate = True
autodoc_default_options = {"members": True, "undoc-members": False, "show-inheritance": False}
autodoc_typehints = "none"          # the numpydoc sections state each argument's form; the annotations would repeat them
# types as written (e.g. "numpy.ndarray (cells,)"), not parsed into cross-references word by word
napoleon_use_param = False
napoleon_use_rtype = False
napoleon_use_ivar = True
intersphinx_mapping = {"python": ("https://docs.python.org/3", None), "numpy": ("https://numpy.org/doc/stable/", None),
                       "pandas": ("https://pandas.pydata.org/docs/", None), "anndata": ("https://anndata.readthedocs.io/en/latest/", None)}
templates_path = []
exclude_patterns = ["_build", "**.ipynb_checkpoints", "tutorials/make_*.py"]
html_theme = "furo"
html_title = "cacoa (Python)"
html_theme_options = {"source_repository": "https://github.com/kharchenkolab/cacoa", "source_branch": "main", "source_directory": "python/docs/"}
