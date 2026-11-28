"""Tools (scverse convention): one function per analysis, on an AnnData object; results as tables."""
from .anndata import cell_type_counts, composition, raw_counts, sample_table

__all__ = ["composition", "cell_type_counts", "sample_table", "raw_counts"]
