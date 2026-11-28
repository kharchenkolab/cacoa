"""Tools (scverse convention): one function per analysis, on an AnnData object; results as tables."""
from .anndata import cell_type_counts, composition, density_map, expression_shifts, pseudobulk, raw_counts, sample_distances, sample_table, shift_map

__all__ = ["composition", "expression_shifts", "shift_map", "density_map", "pseudobulk", "sample_distances", "cell_type_counts", "sample_table", "raw_counts"]
