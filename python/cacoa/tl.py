"""Tools (scverse convention): one function per analysis, on an AnnData object; results as tables."""
from .anndata import cell_type_counts, composition, pseudobulk, raw_counts, sample_distances, sample_table

__all__ = ["composition", "pseudobulk", "sample_distances", "cell_type_counts", "sample_table", "raw_counts"]
