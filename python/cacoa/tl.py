"""Tools (scverse convention): one function per analysis, on an AnnData object; results as tables."""
from .sensitivity import check_sensitivity, check_composition_sensitivity
from .enrichment import enrichment, gene_sets, read_gmt
from .anndata import gene_program_split_test, cell_type_counts, composition, de_per_cell_type, density_map, expression_shifts, gene_programs, pseudobulk, raw_counts, sample_distances, sample_table, shift_map, sample_space, screen_covariates, set_model, variance_partition

__all__ = ["gene_program_split_test", "composition", "expression_shifts", "shift_map", "density_map", "de_per_cell_type", "gene_programs", "pseudobulk", "sample_distances", "cell_type_counts", "sample_table", "raw_counts", "sample_space", "screen_covariates", "variance_partition", "check_sensitivity", "check_composition_sensitivity",
           "set_model", "enrichment", "gene_sets", "read_gmt"]
