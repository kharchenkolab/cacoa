"""The AnnData adapter: the canonical input of cacoa from an AnnData object — the cell table (sample, cell type), the sample
table (per-sample metadata taken from `obs` columns that are constant within a sample), the cell-type counts per sample, and
the raw counts as a scipy CSC matrix (genes x cells) without copying when possible.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import scipy.sparse as sp


def _obs_column(adata, key: str) -> pd.Series:
    if key not in adata.obs.columns:
        raise KeyError(f"{key!r} is not a column of adata.obs")
    return adata.obs[key].astype(str)


def cell_type_counts(adata, sample_key: str, group_key: str) -> pd.DataFrame:
    """Cell-type counts per sample (rows = samples, columns = cell types)."""
    t = pd.crosstab(_obs_column(adata, sample_key), _obs_column(adata, group_key))
    t.index.name = None; t.columns.name = None
    return t


def sample_table(adata, sample_key: str, columns=None) -> pd.DataFrame:
    """Per-sample metadata: the `obs` columns (default: all) that take one value within every sample."""
    obs = adata.obs
    samples = _obs_column(adata, sample_key)
    cols = [c for c in (columns or obs.columns) if c != sample_key]
    out = {}
    for c in cols:
        v = obs[c]
        per = v.groupby(samples.values, observed=True).nunique(dropna=False)
        if (per <= 1).all():
            first = v.groupby(samples.values, observed=True).first()
            out[c] = first
    table = pd.DataFrame(out)
    table.index = table.index.astype(str)
    return table


def raw_counts(adata, layer: str | None = None, use_raw: bool = False) -> sp.csc_matrix:
    """The counts as genes x cells CSC (integer-valued; refused otherwise unless the caller states their nature)."""
    X = adata.raw.X if use_raw else (adata.layers[layer] if layer else adata.X)
    M = sp.csc_matrix(X.T) if sp.issparse(X) else sp.csc_matrix(np.asarray(X).T)
    if M.nnz and np.any(np.abs(M.data - np.round(M.data)) > 1e-8):
        raise ValueError("the matrix does not hold raw counts; pass the counts layer (layer=...) or adata.raw (use_raw=True)")
    return M if M.dtype == np.float64 else M.astype(np.float64)   # counts stored as integers or float32: the core computes in double


def set_model(adata, formula: str, test: str, sample_key: str = "sample", sample_meta: pd.DataFrame | None = None, n_permutations: int = 999,
              block_vars=None):
    """The model every analysis uses (R: `cao$setModel()`): `formula` over the sample table (from `obs`, or `sample_meta`) and
    the tested variable `test`, on the samples of `adata`. Printing it shows the test and its reference level, the adjusting
    covariates, how the samples are relabeled for the p-values and the design issues; pass it to the analyses in place of
    `formula` and `test` (`tl.composition(adata, model)`)."""
    from .model import set_model as _set_model
    meta = sample_table(adata, sample_key) if sample_meta is None else sample_meta
    return _set_model(meta, formula, test, samples=set(_obs_column(adata, sample_key)), n_permutations=n_permutations, block_vars=block_vars)


def composition(adata, formula, test: str | None = None, sample_key: str = "sample", group_key: str = "cell_type", sample_meta: pd.DataFrame | None = None,
                n_randomizations: int = 999, seed: int | None = None, strata_key: str | None = None, exclude_types=None, **options):
    """The composition test on an AnnData object: `formula` and `test` on the sample table (from `obs`, or `sample_meta`).
    `exclude_types` leaves cell types out of the test (R: `cells.to.remove`), for instance types that occur in one condition only.
    `random_baseline=True` fits the formula's grouping term `(1 | g)` as a random baseline per level (R:
    `estimateComposition(random.baseline = TRUE)`; see cacoa.composition.composition)."""
    from .model import resolve_model
    formula, test, sample_meta = resolve_model(formula, test, sample_meta)
    from .composition import composition as _composition
    from .model import build_design
    meta = sample_table(adata, sample_key) if sample_meta is None else sample_meta
    counts = cell_type_counts(adata, sample_key, group_key)
    if exclude_types is not None:
        counts = counts.drop(columns=[t for t in ([exclude_types] if isinstance(exclude_types, str) else list(exclude_types)) if t in counts.columns])
    design = build_design(meta.loc[counts.index.intersection(meta.index)], formula, test)
    if strata_key is not None:   # an explicit stratification instead of the model's plan
        strata = meta.loc[design.F.index, strata_key].to_numpy()
        return _composition(counts, design, n_randomizations=n_randomizations, seed=seed, strata=strata, scheme="freedman-lane", **options)
    return _composition(counts, design, n_randomizations=n_randomizations, seed=seed, meta=meta, **options)


def pseudobulk(adata, sample_key: str = "sample", group_key: str = "cell_type", layer: str | None = None, use_raw: bool = False, **options):
    """Pseudobulk profiles per cell type and sample from an AnnData object (see cacoa.pseudobulk.pseudobulk)."""
    from .pseudobulk import pseudobulk as _pseudobulk
    counts = raw_counts(adata, layer=layer, use_raw=use_raw)
    return _pseudobulk(counts, list(adata.var_names), _obs_column(adata, group_key).to_numpy(), _obs_column(adata, sample_key).to_numpy(), **options)


def sample_distances(adata, sample_key: str = "sample", group_key: str = "cell_type", dist: str = "cor", type_gene_frac: float = 0.05,
                     min_cells_per_sample: int = 10, **options):
    """Per cell type the sample x sample distances of the pseudobulk profiles (see cacoa.pseudobulk.sample_distances)."""
    from .pseudobulk import sample_distances as _sample_distances
    pb = pseudobulk(adata, sample_key, group_key, min_cells_per_sample=min_cells_per_sample, **options)
    return _sample_distances(pb, dist=dist, type_gene_frac=type_gene_frac)


def expression_shifts(adata, formula, test: str | None = None, sample_key: str = "sample", group_key: str = "cell_type", sample_meta: pd.DataFrame | None = None,
                      statistic: str = "gsd", dist: str = "cor", n_permutations: int = 999, seed: int | None = None, min_cells_per_sample: int | None = None,
                      type_gene_frac: float = 0.05, layer: str | None = None, use_raw: bool = False, **options):
    """Cell-type expression shifts on an AnnData object: the pseudobulk profiles per cell type and sample and the test of
    `formula` / `test` on the sample table. `statistic = "gsd"` (the default, as in R): the per-gene statistic; `statistic = "distance"`: the distance model on the profiles' distances (see
    cacoa.shifts.expression_shifts; min_cells_per_sample defaults to 10); `"gsd"`: the per-gene statistic on the normalized
    profiles with the sampling-noise model (see cacoa.gsd.gsd_shifts_per_cell_type; default 5 cells per sample)."""
    from .model import resolve_model
    formula, test, sample_meta = resolve_model(formula, test, sample_meta)
    from .model import build_design
    meta = sample_table(adata, sample_key) if sample_meta is None else sample_meta
    if statistic not in ("distance", "gsd"):
        raise ValueError("statistic must be 'distance' or 'gsd'")
    if min_cells_per_sample is None:
        min_cells_per_sample = 10 if statistic == "distance" else 5
    pb = pseudobulk(adata, sample_key, group_key, layer=layer, use_raw=use_raw, min_cells_per_sample=min_cells_per_sample)
    design = build_design(meta.loc[[s for s in meta.index if s in pb.n_cells.columns]], formula, test)
    if statistic == "distance":
        from .pseudobulk import sample_distances as _sample_distances
        from .shifts import expression_shifts as _expression_shifts
        D = _sample_distances(pb, dist=dist, type_gene_frac=type_gene_frac)
        return _expression_shifts(D, design, meta, dist=dist, n_permutations=n_permutations, seed=seed, n_cells=pb.n_cells, **options)
    from .gsd import gsd_shifts_per_cell_type
    counts = raw_counts(adata, layer=layer, use_raw=use_raw)
    genes = list(adata.var_names); gi = np.array([genes.index(g) for g in pb.genes])
    lib = np.asarray(counts.sum(axis=0)).ravel()
    return gsd_shifts_per_cell_type(counts[gi], pb.genes, _obs_column(adata, sample_key).to_numpy(), _obs_column(adata, group_key).to_numpy(), design, meta, lib,
                                    min_cells_per_sample=min_cells_per_sample, neighbourhood_gene_frac=type_gene_frac, n_permutations=n_permutations, seed=seed, **options)


def shift_map(adata, formula, test: str | None = None, sample_key: str = "sample", group_key: str | None = "cell_type", graph_key: str = "connectivities",
              sample_meta: pd.DataFrame | None = None, min_gene_frac: float = 0.01, scale="auto", n_permutations: int = 499, seed: int = 1, layer: str | None = None,
              use_raw: bool = False, n_cores: int = 1, **options):
    """The cluster-free expression-shift map on an AnnData object: the gsd statistic on diffusion neighborhoods of the cell graph
    `adata.obsp[graph_key]` (symmetric), genes detected in at least `min_gene_frac` of the cells, the scale chosen among the
    candidates (see cacoa.shiftmap.shift_map). Returns a ShiftMap whose `cells` table is indexed by the cell names."""
    from .model import resolve_model
    formula, test, sample_meta = resolve_model(formula, test, sample_meta)
    from .model import build_design
    from .shiftmap import shift_map as _shift_map
    meta = sample_table(adata, sample_key) if sample_meta is None else sample_meta
    counts = raw_counts(adata, layer=layer, use_raw=use_raw)
    det = np.asarray((counts > 0).mean(axis=1)).ravel(); o = np.argsort(-det, kind="stable"); gi = o[det[o] >= min_gene_frac]
    genes = [adata.var_names[i] for i in gi]
    spc = _obs_column(adata, sample_key).to_numpy()
    design = build_design(meta.loc[[s for s in meta.index if s in set(spc)]], formula, test)
    A = adata.obsp[graph_key]
    groups = _obs_column(adata, group_key).to_numpy() if group_key is not None and group_key in adata.obs.columns else None
    return _shift_map(counts[gi], genes, spc, design, meta, A, cell_names=np.asarray(adata.obs_names), groups=groups, scale=scale, n_permutations=n_permutations, seed=seed,
                      n_cores=n_cores, **options)


def density_map(adata, formula, test: str | None = None, sample_key: str = "sample", group_key: str | None = "cell_type", graph_key: str = "connectivities",
                sample_meta: pd.DataFrame | None = None, scale="auto", n_permutations: int = 999, seed: int = 1, n_cores: int = 1, **options):
    """The cell-density map on an AnnData object: per sample the heat-kernel density of its cells on `adata.obsp[graph_key]`, the
    per-cell test of `formula` / `test` on the log densities under the model's relabelings, on diffusion neighborhoods at the
    chosen scale (see cacoa.density.density_map). Returns a DensityMap whose `cells` table is indexed by the cell names."""
    from .model import resolve_model
    formula, test, sample_meta = resolve_model(formula, test, sample_meta)
    from .density import density_map as _density_map
    from .model import build_design
    meta = sample_table(adata, sample_key) if sample_meta is None else sample_meta
    spc = _obs_column(adata, sample_key).to_numpy()
    design = build_design(meta.loc[[s for s in meta.index if s in set(spc)]], formula, test)
    groups = _obs_column(adata, group_key).to_numpy() if group_key is not None and group_key in adata.obs.columns else None
    return _density_map(adata.obsp[graph_key], spc, design, meta, cell_names=np.asarray(adata.obs_names), groups=groups, scale=scale, n_permutations=n_permutations, seed=seed,
                        n_cores=n_cores, **options)


def de_per_cell_type(adata, formula, test: str | None = None, sample_key: str = "sample", group_key: str = "cell_type", sample_meta: pd.DataFrame | None = None,
                     layer: str | None = None, use_raw: bool = False, **options):
    """Differential expression per cell type on an AnnData object: pseudobulk counts per cell type and sample, DESeq2's Wald test
    through pydeseq2 on the model's design (see cacoa.de.de_per_cell_type)."""
    from .model import resolve_model
    formula, test, sample_meta = resolve_model(formula, test, sample_meta)
    from .de import de_per_cell_type as _de
    from .model import build_design
    meta = sample_table(adata, sample_key) if sample_meta is None else sample_meta
    counts = raw_counts(adata, layer=layer, use_raw=use_raw)
    spc = _obs_column(adata, sample_key).to_numpy()
    design = build_design(meta.loc[[s for s in meta.index if s in set(spc)]], formula, test)
    return _de(counts, list(adata.var_names), spc, _obs_column(adata, group_key).to_numpy(), design, meta, **options)


def gene_programs(adata, formula, test: str | None = None, n_programs: int | None = None, sample_key: str = "sample", group_key: str | None = "cell_type", graph_key: str = "connectivities",
                  sample_meta: pd.DataFrame | None = None, min_cell_frac: float = 0.01, z_min: float = 2.0, seed: int = 1, n_cores: int = 1, **map_options):
    """Gene programs on an AnnData object: the shift map with its per-gene evidence kept (see `shift_map`), then the programs
    (see cacoa.programs.gene_programs). Returns (GenePrograms, ShiftMap)."""
    from .model import resolve_model
    formula, test, sample_meta = resolve_model(formula, test, sample_meta)
    from .programs import gene_programs as _programs
    sm = shift_map(adata, formula, test, sample_key=sample_key, group_key=group_key, graph_key=graph_key, sample_meta=sample_meta, seed=seed, n_cores=n_cores, keep_genes=True, **map_options)
    counts = raw_counts(adata)
    det = np.asarray((counts > 0).mean(axis=1)).ravel(); o = np.argsort(-det, kind="stable"); gi = o[det[o] >= map_options.get("min_gene_frac", 0.01)]
    genes = [adata.var_names[i] for i in gi]
    return _programs(sm.genes, genes, cell_names=sm.cells.index, n_programs=n_programs, min_cell_frac=min_cell_frac, z_min=z_min, seed=seed), sm


def gene_program_split_test(adata, formula: str, test: str, sample_key: str = "sample", group_key: str | None = "cell_type", graph_key: str = "connectivities",
                            sample_meta: pd.DataFrame | None = None, min_gene_frac: float = 0.01, layer: str | None = None, use_raw: bool = False, n_cores: int = 1, **options):
    """The split-sample test of gene programs on an AnnData object: programs found on a random half of the samples, each tested on
    the other half by the shift map on its genes (see cacoa.programs.split_test). Returns a SplitTest."""
    from .model import build_design  # noqa: F401  (the design is built per half inside split_test)
    from .programs import split_test as _split
    meta = sample_table(adata, sample_key) if sample_meta is None else sample_meta
    counts = raw_counts(adata, layer=layer, use_raw=use_raw)
    det = np.asarray((counts > 0).mean(axis=1)).ravel(); o = np.argsort(-det, kind="stable"); gi = o[det[o] >= min_gene_frac]
    genes = [adata.var_names[i] for i in gi]
    spc = _obs_column(adata, sample_key).to_numpy()
    groups = _obs_column(adata, group_key).to_numpy() if group_key is not None and group_key in adata.obs.columns else None
    return _split(counts[gi], genes, spc, meta, formula, test, adata.obsp[graph_key], cell_names=np.asarray(adata.obs_names), groups=groups, n_cores=n_cores, **options)


def sample_space(adata, space: str = "expression", sample_key: str = "sample", group_key: str = "cell_type", sample_meta: pd.DataFrame | None = None,
                 dist: str = "cor", min_cells_per_sample: int = 10, weighting: str = "cells", distances: dict | None = None, adjust_for=None) -> pd.DataFrame:
    """The samples x samples distance of one sample space (R: the spaces of plotSampleDistances() and screenCovariates()):
    `"expression"`, the per-cell-type pseudobulk distances averaged over the cell types, a pair weighted in a type by
    sqrt(min(cells)) of its two samples; `"composition"`, the Euclidean distance of the centered log-ratio coordinates of
    the cell-type counts. `distances`: per-cell-type matrices already computed (`sample_distances()`). `adjust_for`: columns of
    the sample table regressed out of the Gower matrix (R: getSampleDistanceMatrix(adjust.for =); the model's variables give
    the distances left after the model, R's `values = "residual"`); samples with missing values are dropped."""
    if adjust_for is not None:
        from .shifts import as_squared_distance, gower_center, hat_info, uncenter_gower
        from .screen import covariate_columns
        meta = sample_table(adata, sample_key) if sample_meta is None else sample_meta
        D = sample_space(adata, space, sample_key, group_key, meta, dist=dist, min_cells_per_sample=min_cells_per_sample, weighting=weighting, distances=distances)
        vs = [adjust_for] if isinstance(adjust_for, str) else list(adjust_for); m = meta.loc[D.index]
        Z = pd.concat([covariate_columns(m, v) for v in vs], axis=1); ok = Z.notna().all(axis=1).to_numpy(); dt = "l2" if space == "composition" else dist
        G = gower_center(as_squared_distance(D.to_numpy()[np.ix_(ok, ok)], dt)); X = np.c_[np.ones(ok.sum()), Z[ok].to_numpy(dtype=float)]
        R = np.eye(ok.sum()) - hat_info(X).H; D2 = uncenter_gower(R @ G @ R); keep = D.index[ok]
        return pd.DataFrame(np.sqrt(D2) if dt == "l2" else D2, index=keep, columns=keep)
    from .composition import clr_coordinates
    from .screen import joint_distance
    counts = cell_type_counts(adata, sample_key, group_key)
    if sample_meta is not None:
        counts = counts.loc[counts.index.intersection(sample_meta.index)]
    if space == "composition":
        z = clr_coordinates(counts.loc[:, counts.sum() > 0]).to_numpy()
        D = np.sqrt(np.maximum(((z[:, None, :] - z[None, :, :]) ** 2).sum(axis=2), 0))
        return pd.DataFrame(D, index=counts.index, columns=counts.index)
    if space != "expression":
        raise ValueError("space must be 'expression' or 'composition'")
    Dl = distances if distances is not None else sample_distances(adata, sample_key, group_key, dist=dist, min_cells_per_sample=min_cells_per_sample)
    if sample_meta is not None:
        Dl = {k: v.loc[v.index.isin(sample_meta.index), v.index.isin(sample_meta.index)] for k, v in Dl.items()}
    return joint_distance(Dl, {ct: counts[ct] for ct in Dl if ct in counts.columns}, weighting=weighting)


def screen_covariates(adata, covariates=None, sample_key: str = "sample", group_key: str = "cell_type", sample_meta: pd.DataFrame | None = None,
                      mode: str = "both", adjust_for: str | None = None, test: str | None = None, summary_rows=("expression", "composition"), dist: str = "cor",
                      n_permutations: int = 199, seed: int = 1, min_cells_per_sample: int = 10, min_samples_per_type: int = 6, alpha: float = 0.05):
    """The covariate screen (R: cao$screenCovariates()): for every covariate of the sample table and cell type, the share of
    the between-sample expression variation it explains (chance-corrected R2) alone and next to the other covariates, with
    permutation p-values; summary rows for all cell types together and for the composition. `test` names the tested
    variable (flagged when a covariate is associated with it). Returns a `cacoa.screen.CovariateScreen`."""
    from .screen import screen_covariates as _screen
    meta = sample_table(adata, sample_key) if sample_meta is None else sample_meta
    Dl = sample_distances(adata, sample_key, group_key, dist=dist, min_cells_per_sample=min_cells_per_sample)
    Dl = {k: v.loc[v.index.isin(meta.index), v.index.isin(meta.index)] for k, v in Dl.items()}
    D = {}; dist_of = {}; summ = []
    for sr in summary_rows:
        name = {"expression": "all cell types", "composition": "composition"}[sr]
        M = sample_space(adata, sr, sample_key, group_key, meta, dist=dist, distances=Dl)
        if np.any(np.abs(M.to_numpy()) > 1e-12):
            D[name] = M; summ.append(name); dist_of[name] = "l2" if sr == "composition" else dist
    D.update(Dl)
    from .model import Model
    if isinstance(test, Model):
        test = test.test
    tv = test.split(":")[0].strip() if test else None
    return _screen(D, meta, covariates=covariates, mode=mode, adjust_for=adjust_for, dist=dist, test_variable=tv, n_permutations=n_permutations,
                   min_samples_per_type=min_samples_per_type, alpha=alpha, seed=seed, summary=summ, dist_of=dist_of)


def variance_partition(adata, covariates, sample_key: str = "sample", group_key: str = "cell_type", sample_meta: pd.DataFrame | None = None,
                       dist: str = "cor", min_cells_per_sample: int = 10) -> pd.DataFrame:
    """Per cell type, the unique, shared and residual fractions of the between-sample expression variation explained by 2-4
    covariates, chance-corrected (R: cao$plotVariancePartition(return.table = TRUE)). Rows: cell types."""
    from .screen import variance_partition as _vp
    meta = sample_table(adata, sample_key) if sample_meta is None else sample_meta
    Dl = sample_distances(adata, sample_key, group_key, dist=dist, min_cells_per_sample=min_cells_per_sample); out = {}
    for ct, D in Dl.items():
        D = D.loc[D.index.isin(meta.index), D.index.isin(meta.index)]
        r = _vp(D, meta, list(covariates), dist=dist) if len(D) >= 6 else None
        if r is not None:
            out[ct] = r
    return pd.DataFrame(out).T
