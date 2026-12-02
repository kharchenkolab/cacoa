"""The AnnData adapter: the canonical input of cacoa from an AnnData object — the cell table (sample, cell type), the sample
table (per-sample metadata taken from `obs` columns that are constant within a sample), the cell-type counts per sample, and
the raw counts as a scipy CSC matrix (n_genes x n_cells) without copying when possible.
"""
from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
import scipy.sparse as sp


def _obs_column(adata, key: str) -> pd.Series:
    if key not in adata.obs.columns:
        raise KeyError(f"{key!r} is not a column of adata.obs")
    return adata.obs[key].astype(str)


def cell_type_counts(adata, sample_key: str, group_key: str) -> pd.DataFrame:
    """Cell-type counts per sample.

    Parameters
    ----------
    adata : anndata.AnnData
        The cells, with the sample and cell type of each cell in ``obs``.
    sample_key : str
        Column of ``obs`` with the sample of each cell.
    group_key : str
        Column of ``obs`` with the cell type of each cell.

    Returns
    -------
    pandas.DataFrame (rows = samples, columns = cell types)
        Number of cells of each type in each sample (labels as str).
    """
    t = pd.crosstab(_obs_column(adata, sample_key), _obs_column(adata, group_key))
    t.index.name = None; t.columns.name = None
    return t


def sample_table(adata, sample_key: str, columns=None) -> pd.DataFrame:
    """Per-sample metadata: the `obs` columns that take one value within every sample.

    Parameters
    ----------
    adata : anndata.AnnData
        The cells, with the sample and cell type of each cell in ``obs``.
    sample_key : str
        Column of ``obs`` with the sample of each cell (not itself a column of the result).
    columns : sequence of str, optional
        The ``obs`` columns to consider; None considers all. Columns that vary within a sample are left out.

    Returns
    -------
    pandas.DataFrame (rows = samples, columns = covariates)
        One row per sample (index = sample names as str), each kept column's value in that sample.
    """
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
    """The counts as a genes x cells CSC matrix. Non-integer values are refused (normalized data in ``X``): pass the counts
    layer or ``adata.raw``.

    Parameters
    ----------
    adata : anndata.AnnData
        The cells, with raw counts in ``X``, a layer or ``adata.raw``.
    layer : str, optional
        Key of ``layers`` holding the raw counts; None uses ``X``.
    use_raw : bool, default False
        Take the counts from ``adata.raw.X`` (overrides `layer`).

    Returns
    -------
    scipy.sparse.csc_matrix (n_genes x n_cells)
        The counts as float64.
    """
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
    `formula` and `test` (`tl.composition(adata, model)`).

    Parameters
    ----------
    adata : anndata.AnnData
        The cells, with the sample and cell type of each cell in ``obs``.
    formula : str
        Model formula over the sample table, e.g. ``"~ diagnosis + age + (1 | batch)"``; ``(1 | g)`` terms restrict the
        relabelings to the levels of ``g``.
    test : str
        The tested variable: a column of the sample table (two levels, or numeric for a slope), or ``"var: target vs reference"``.
    sample_key : str, default "sample"
        Column of ``obs`` with the sample of each cell.
    sample_meta : pandas.DataFrame (rows = samples, columns = covariates), optional
        The sample table; None takes the ``obs`` columns constant within every sample (`sample_table()`).
    n_permutations : int, default 999
        Number of relabelings drawn for the p-values when they are not enumerated; sets the smallest attainable p-value.
    block_vars : sequence of str, optional
        Variables within whose levels the tested variable is exchanged; None takes the formula's ``(1 | g)`` terms.

    Returns
    -------
    Model
        The formula, test, sample table, ``design``, relabeling ``plan`` and ``issues`` (see `cacoa.model.Model`).
    """
    from .model import set_model as _set_model
    meta = sample_table(adata, sample_key) if sample_meta is None else sample_meta
    have = set(_obs_column(adata, sample_key).astype(str)); rows = set(map(str, meta.index))
    show = lambda x: ", ".join(sorted(x)[:10]) + (f" and {len(x) - 10} more" if len(x) > 10 else "")
    no_meta, no_cells = have - rows, rows - have
    if no_meta == have:
        raise ValueError(f"none of the samples of adata (e.g. {show(no_meta)}) is a row of sample_meta")
    if no_meta:   # as R's constructor: their cells are left out of the analyses
        warnings.warn(f"{len(no_meta)} sample(s) of adata have no row in sample_meta; their cells are left out: {show(no_meta)}", stacklevel=2)
    model = _set_model(meta, formula, test, samples=have, n_permutations=n_permutations, block_vars=block_vars)
    if no_cells:
        model.issues.append(("note", f"{len(no_cells)} sample(s) of the sample table have no cells and are left out: {show(no_cells)}"))
    return model


def composition(adata, formula, test: str | None = None, sample_key: str = "sample", group_key: str = "cell_type", sample_meta: pd.DataFrame | None = None,
                n_randomizations: int = 999, seed: int | None = 1, exclude_types=None, **options):
    """The composition test on an AnnData object (R: cao$estimateComposition()): the cell-type counts per sample in centered
    log-ratio coordinates, `formula` and `test` on the sample table, relabeling p-values per cell type.

    Parameters
    ----------
    adata : anndata.AnnData
        The cells, with the sample and cell type of each cell in ``obs``.
    formula : str or Model
        Model formula over the sample table, e.g. ``"~ diagnosis + age + (1 | batch)"``, or a model from ``set_model()`` (then
        `test` and `sample_meta` come from it).
    test : str, optional
        The tested variable: a column of the sample table, or ``"var: target vs reference"``; required when `formula` is a
        string.
    sample_key : str, default "sample"
        Column of ``obs`` with the sample of each cell.
    group_key : str, default "cell_type"
        Column of ``obs`` with the cell type of each cell.
    sample_meta : pandas.DataFrame (rows = samples, columns = covariates), optional
        The sample table; None takes the model's, else the ``obs`` columns constant within every sample (`sample_table()`).
    n_randomizations : int, default 999
        Number of relabelings of the samples for the p-values (fewer when the model's plan enumerates all distinct ones).
    seed : int or None, default 1
        Seed of the relabelings; None draws one.
    exclude_types : str or sequence of str, optional
        Cell types left out of the test (R: `cells.to.remove`), for instance types that occur in one condition only.
    **options
        Forwarded to `cacoa.composition.composition`: ``random_baseline`` (fit the formula's ``(1 | g)`` as a random baseline per
        level; R: `estimateComposition(random.baseline = TRUE)`), ``scheme``, ``zero_pseudocount``, ``scale_pseudocount``,
        ``n_cores``.

    Returns
    -------
    cacoa.composition.Composition
        Per cell type the ``loadings`` (clr effect), ``se``, ``stat``, ``p_value`` and ``p_adjusted``, the ``global_p``, the
        samples x cell types ``clr`` coordinates, the leave-one-out loadings ``loo`` and the ``null_loadings``.
    """
    from .model import resolve_model
    formula, test, sample_meta = resolve_model(formula, test, sample_meta)
    from .composition import composition as _composition
    from .model import build_design
    meta = sample_table(adata, sample_key) if sample_meta is None else sample_meta
    counts = cell_type_counts(adata, sample_key, group_key)
    if exclude_types is not None:
        counts = counts.drop(columns=[t for t in ([exclude_types] if isinstance(exclude_types, str) else list(exclude_types)) if t in counts.columns])
    design = build_design(meta.loc[counts.index.intersection(meta.index)], formula, test)
    return _composition(counts, design, n_randomizations=n_randomizations, seed=seed, meta=meta, **options)


def pseudobulk(adata, sample_key: str = "sample", group_key: str = "cell_type", layer: str | None = None, use_raw: bool = False, **options):
    """Pseudobulk profiles per cell type and sample from an AnnData object (see cacoa.pseudobulk.pseudobulk).

    Parameters
    ----------
    adata : anndata.AnnData
        The cells: raw counts in ``X`` (or `layer`, or ``adata.raw``), the sample and cell type of each cell in ``obs``.
    sample_key : str, default "sample"
        Column of ``obs`` with the sample of each cell.
    group_key : str, default "cell_type"
        Column of ``obs`` with the cell type of each cell.
    layer : str, optional
        Key of ``layers`` holding the raw counts; None uses ``X``.
    use_raw : bool, default False
        Take the counts from ``adata.raw.X`` (overrides `layer`).
    **options
        Forwarded to `cacoa.pseudobulk.pseudobulk`: ``min_cells_per_sample``, ``min_gene_frac``, ``genes``, ``samples``,
        ``normalization``, ``scale``.

    Returns
    -------
    cacoa.pseudobulk.Pseudobulk
        ``profiles`` (per cell type a samples x genes DataFrame of log-normalized expression), ``n_cells`` (cell types x
        samples), ``genes``, ``det_frac`` (cell types x genes) and ``scale``.
    """
    from .pseudobulk import pseudobulk as _pseudobulk
    counts = raw_counts(adata, layer=layer, use_raw=use_raw)
    return _pseudobulk(counts, list(adata.var_names), _obs_column(adata, group_key).to_numpy(), _obs_column(adata, sample_key).to_numpy(), **options)


def sample_distances(adata, sample_key: str = "sample", group_key: str = "cell_type", dist: str = "cor", type_gene_frac: float = 0.05,
                     min_cells_per_sample: int = 10, **options):
    """Per cell type the sample x sample distances of the pseudobulk profiles (see cacoa.pseudobulk.sample_distances).

    Parameters
    ----------
    adata : anndata.AnnData
        The cells: raw counts in ``X`` (or `layer`, or ``adata.raw``), the sample and cell type of each cell in ``obs``.
    sample_key : str, default "sample"
        Column of ``obs`` with the sample of each cell.
    group_key : str, default "cell_type"
        Column of ``obs`` with the cell type of each cell.
    dist : {"cor", "l2", "l1"}, default "cor"
        Distance between the pseudobulk profiles: 1 - correlation (genes centered over the samples), Euclidean or Manhattan.
    type_gene_frac : float, default 0.05
        Per cell type, the genes used are those detected in at least this fraction of the type's cells.
    min_cells_per_sample : int, default 10
        Fewest cells of a type in a sample for that sample to enter the type's pseudobulk (and distances).
    **options
        Forwarded to `pseudobulk()`: ``layer``, ``use_raw``, ``min_gene_frac``, ``genes``, ``normalization``, ``scale``.

    Returns
    -------
    dict of str to pandas.DataFrame (n_samples x n_samples)
        Per cell type the distance matrix over the samples that have a profile of the type.
    """
    from .pseudobulk import sample_distances as _sample_distances
    pb = pseudobulk(adata, sample_key, group_key, min_cells_per_sample=min_cells_per_sample, **options)
    return _sample_distances(pb, dist=dist, type_gene_frac=type_gene_frac)


def expression_shifts(adata, formula, test: str | None = None, sample_key: str = "sample", group_key: str = "cell_type", sample_meta: pd.DataFrame | None = None,
                      statistic: str = "gsd", dist: str = "cor", n_permutations: int = 999, seed: int | None = None, min_cells_per_sample: int | None = None,
                      type_gene_frac: float = 0.05, layer: str | None = None, use_raw: bool = False, **options):
    """Cell-type expression shifts on an AnnData object (R: cao$estimateExpressionShifts()): the pseudobulk profiles per cell
    type and sample and the test of `formula` / `test` on the sample table.

    The effect sizes are bias-corrected: the distance expected from sampling and donor noise alone is subtracted, so an estimate
    is unbiased and can be negative when the true shift is near zero. A negative value, like any value inside the grey noise
    band of ``pl.expression_shifts()``, means no shift beyond the noise.

    Parameters
    ----------
    adata : anndata.AnnData
        The cells: raw counts in ``X`` (or `layer`, or ``adata.raw``), the sample and cell type of each cell in ``obs``.
    formula : str or Model
        Model formula over the sample table, e.g. ``"~ diagnosis + age + (1 | batch)"``, or a model from ``set_model()`` (then
        `test` and `sample_meta` come from it).
    test : str, optional
        The tested variable: a column of the sample table, or ``"var: target vs reference"``; required when `formula` is a
        string.
    sample_key : str, default "sample"
        Column of ``obs`` with the sample of each cell.
    group_key : str, default "cell_type"
        Column of ``obs`` with the cell type of each cell.
    sample_meta : pandas.DataFrame (rows = samples, columns = covariates), optional
        The sample table; None takes the model's, else the ``obs`` columns constant within every sample (`sample_table()`).
    statistic : {"gsd", "distance"}, default "gsd"
        ``"gsd"`` (as in R): the per-gene statistic on the normalized profiles with the sampling-noise model (see
        cacoa.gsd.gsd_shifts_per_cell_type); ``"distance"``: the distance model on the profiles' distances (see
        cacoa.shifts.expression_shifts).
    dist : {"cor", "l2", "l1"}, default "cor"
        Distance between the pseudobulk profiles; used by ``statistic="distance"`` only.
    n_permutations : int, default 999
        Number of relabelings of the samples for the p-values.
    seed : int, optional
        Seed of the relabelings; None draws a random seed (recorded in ``settings``).
    min_cells_per_sample : int, optional
        Fewest cells of a type in a sample for that sample to enter the type's test; None uses 10 for ``"distance"`` and 5 for
        ``"gsd"``.
    type_gene_frac : float, default 0.05
        Gene detection threshold: for ``"distance"`` the genes detected in at least this fraction of the type's cells, for
        ``"gsd"`` the detection fraction a gene needs in a unit (``neighbourhood_gene_frac``).
    layer : str, optional
        Key of ``layers`` holding the raw counts; None uses ``X``.
    use_raw : bool, default False
        Take the counts from ``adata.raw.X`` (overrides `layer`).
    **options
        Forwarded to cacoa.shifts.expression_shifts (``"distance"``: e.g. ``min_samp_per_level``, ``influence``,
        ``bias_correct``, ``permutation``, ``block_vars``, ``alpha``) or cacoa.gsd.gsd_shifts_per_cell_type (``"gsd"``: e.g.
        ``min_samp_per_level``, ``influence``, ``n_null``, ``robust``, ``n_cores``, ``permutation``, ``block_vars``).

    Returns
    -------
    cacoa.gsd.GsdShifts or cacoa.shifts.ExpressionShifts
        ``results``: one row per cell type (and effect) with the shift estimate, ``p`` and ``padj``; ``global_p``; the
        leave-one-sample-out ``influence``; ``skipped`` cell types; the ``design`` and ``settings``. ``"gsd"`` adds the per-gene
        statistics ``genes``; ``"distance"`` adds the ``wide`` table and the ``distances``.
    """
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
    """The cluster-free expression-shift map on an AnnData object (R: cao$estimateShiftMap()): the gsd statistic on
    diffusion neighborhoods of the cell graph `adata.obsp[graph_key]` (symmetric), the scale chosen among the
    candidates (see cacoa.shiftmap.shift_map).

    Parameters
    ----------
    adata : anndata.AnnData
        The cells: raw counts in ``X`` (or `layer`, or ``adata.raw``), the sample and cell type of each cell in ``obs``.
    formula : str or Model
        Model formula over the sample table, e.g. ``"~ diagnosis + age + (1 | batch)"``, or a model from ``set_model()`` (then
        `test` and `sample_meta` come from it).
    test : str, optional
        The tested variable: a column of the sample table, or ``"var: target vs reference"``; required when `formula` is a
        string.
    sample_key : str, default "sample"
        Column of ``obs`` with the sample of each cell.
    group_key : str or None, default "cell_type"
        Column of ``obs`` with a cell label (e.g. the cell type) for the per-group summaries of the map; None, or a column not in
        ``obs``, skips them.
    graph_key : str, default "connectivities"
        Key of ``obsp`` holding the cell graph (a symmetric cells x cells adjacency, e.g. the kNN connectivities).
    sample_meta : pandas.DataFrame (rows = samples, columns = covariates), optional
        The sample table; None takes the model's, else the ``obs`` columns constant within every sample (`sample_table()`).
    min_gene_frac : float, default 0.01
        The genes tested: those detected in at least this fraction of all cells.
    scale : "auto", float in (0, 1) or sequence of float, default "auto"
        Neighborhood size as a share of the cells: ``"auto"`` chooses among the candidate scales (tested by relabeling), one
        value fixes it, several are reported as a scan.
    n_permutations : int, default 499
        Number of relabelings of the samples for the p-values.
    seed : int, default 1
        Seed of the relabelings.
    layer : str, optional
        Key of ``layers`` holding the raw counts; None uses ``X``.
    use_raw : bool, default False
        Take the counts from ``adata.raw.X`` (overrides `layer`).
    n_cores : int, default 1
        Number of threads.
    **options
        Forwarded to cacoa.shiftmap.shift_map, e.g. ``auto_scales`` (the candidates of ``"auto"``), ``effect_scale``,
        ``keep_genes`` (keep the per-cell gene evidence).

    Returns
    -------
    cacoa.shiftmap.ShiftMap
        ``cells`` (indexed by the cell names): ``stat``, ``p``, ``q``, ``shift``, ``best`` (scale), ``z_pooled``, ``z_adj``; the
        ``scan`` over the scales, the ``scale`` used and ``settings``.
    """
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
    """The cell-density map on an AnnData object (R: cao$estimateDensityMap()): per sample the heat-kernel
    density of its cells on `adata.obsp[graph_key]`, the per-cell test of `formula` / `test` on the log densities
    under the model's relabelings, on diffusion neighborhoods at the chosen scale (see cacoa.density.density_map).

    Parameters
    ----------
    adata : anndata.AnnData
        The cells, with the sample and cell type of each cell in ``obs``.
    formula : str or Model
        Model formula over the sample table, e.g. ``"~ diagnosis + age + (1 | batch)"``, or a model from ``set_model()`` (then
        `test` and `sample_meta` come from it).
    test : str, optional
        The tested variable: a column of the sample table, or ``"var: target vs reference"``; required when `formula` is a
        string.
    sample_key : str, default "sample"
        Column of ``obs`` with the sample of each cell.
    group_key : str or None, default "cell_type"
        Column of ``obs`` with a cell label (e.g. the cell type) for the per-group summaries of the map; None, or a column not in
        ``obs``, skips them.
    graph_key : str, default "connectivities"
        Key of ``obsp`` holding the cell graph (a symmetric cells x cells adjacency, e.g. the kNN connectivities).
    sample_meta : pandas.DataFrame (rows = samples, columns = covariates), optional
        The sample table; None takes the model's, else the ``obs`` columns constant within every sample (`sample_table()`).
    scale : "auto", float in (0, 1) or sequence of float, default "auto"
        Neighborhood size as a share of the cells: ``"auto"`` chooses among the candidate scales, one value fixes it, several
        are reported as a scan.
    n_permutations : int, default 999
        Number of relabelings of the samples for the p-values.
    seed : int, default 1
        Seed of the relabelings.
    n_cores : int, default 1
        Number of threads.
    **options
        Forwarded to cacoa.density.density_map, e.g. ``auto_scales``, ``effect_scale``, ``alternative``, ``kernel_alpha``.

    Returns
    -------
    cacoa.density.DensityMap
        ``cells`` (indexed by the cell names): ``p``, ``q``, ``effect``, ``best`` (scale), ``z_pooled``, ``z_adj``; the ``scan``
        over the scales, the ``scale`` used and ``settings``.
    """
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


def de_per_cell_type(adata, formula, test: str | None = None, method: str = "DESeq2.Wald", sample_key: str = "sample", group_key: str = "cell_type",
                     sample_meta: pd.DataFrame | None = None, layer: str | None = None, use_raw: bool = False, **options):
    """Differential expression per cell type on an AnnData object (R: cao$estimateDEPerCellType()): pseudobulk counts per cell
    type and sample, tested on the model's design by DESeq2's Wald test (through pydeseq2) or by limma-voom (native; see
    cacoa.de.de_per_cell_type).

    Parameters
    ----------
    adata : anndata.AnnData
        The cells: raw counts in ``X`` (or `layer`, or ``adata.raw``), the sample and cell type of each cell in ``obs``.
    formula : str or Model
        Model formula over the sample table, e.g. ``"~ diagnosis + age + (1 | batch)"``, or a model from ``set_model()`` (then
        `test` and `sample_meta` come from it).
    test : str, optional
        The tested variable: a column of the sample table, or ``"var: target vs reference"``; required when `formula` is a
        string.
    method : {"DESeq2.Wald", "limma-voom"}, default "DESeq2.Wald"
        The DE test (R: ``test`` of ``estimateDEPerCellType()``): DESeq2's Wald test through pydeseq2 (the optional ``de``
        extra), or limma-voom, native, with a grouping term ``(1 | g)`` as an intra-block correlation.
    sample_key : str, default "sample"
        Column of ``obs`` with the sample of each cell.
    group_key : str, default "cell_type"
        Column of ``obs`` with the cell type of each cell.
    sample_meta : pandas.DataFrame (rows = samples, columns = covariates), optional
        The sample table; None takes the model's, else the ``obs`` columns constant within every sample (`sample_table()`).
    layer : str, optional
        Key of ``layers`` holding the raw counts; None uses ``X``.
    use_raw : bool, default False
        Take the counts from ``adata.raw.X`` (overrides `layer`).
    **options
        Forwarded to cacoa.de.de_per_cell_type: ``min_cell_count``, ``min_cell_frac``, ``min_samp_per_level``,
        ``independent_filtering``, ``cooks_cutoff``, ``n_cpus``, ``verbose``, ``test``.

    Returns
    -------
    cacoa.de.DEResults
        ``results``: per cell type a DataFrame (Gene, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj, ...); the pseudobulk
        ``counts``, ``skipped`` cell types, the ``design``; ``table()`` gives one long table.
    """
    from .model import resolve_model
    formula, test, sample_meta = resolve_model(formula, test, sample_meta)
    from .de import de_per_cell_type as _de
    from .model import build_design
    meta = sample_table(adata, sample_key) if sample_meta is None else sample_meta
    counts = raw_counts(adata, layer=layer, use_raw=use_raw)
    spc = _obs_column(adata, sample_key).to_numpy()
    design = build_design(meta.loc[[s for s in meta.index if s in set(spc)]], formula, test)
    return _de(counts, list(adata.var_names), spc, _obs_column(adata, group_key).to_numpy(), design, meta, test=method, **options)


def gene_programs(adata, formula, test: str | None = None, n_programs: int | None = 10, sample_key: str = "sample", group_key: str | None = "cell_type", graph_key: str = "connectivities",
                  sample_meta: pd.DataFrame | None = None, min_cell_frac: float = 0.01, z_min: float = 2.0, max_genes: int = 1000, seed: int = 1,
                  n_cores: int = 1, shift_map=None, method: str = "pam", **map_options):
    """Gene programs on an AnnData object: the shift map with its per-gene evidence kept (see `shift_map`), then groups of genes
    whose change rises and falls together across the cells (see cacoa.programs.gene_programs). Descriptive; see
    `gene_program_split_test()` for a test.

    Parameters
    ----------
    adata : anndata.AnnData
        The cells: raw counts in ``X`` (or `layer`, or ``adata.raw``), the sample and cell type of each cell in ``obs``.
    formula : str or Model
        Model formula over the sample table, e.g. ``"~ diagnosis + age + (1 | batch)"``, or a model from ``set_model()`` (then
        `test` and `sample_meta` come from it).
    test : str, optional
        The tested variable: a column of the sample table, or ``"var: target vs reference"``; required when `formula` is a
        string.
    n_programs : int or None, default 10
        Number of programs (R: ``n.programs = 10``); None chooses it by the silhouette among 2 to 10.
    method : {"pam", "ward"}, default "pam"
        Clustering of the genes' effects (R: ``method``); the programs are numbered from the most to the least localized.
    sample_key : str, default "sample"
        Column of ``obs`` with the sample of each cell.
    group_key : str or None, default "cell_type"
        Column of ``obs`` with a cell label (e.g. the cell type) for the per-group summaries of the map; None, or a column not in
        ``obs``, skips them.
    graph_key : str, default "connectivities"
        Key of ``obsp`` holding the cell graph (a symmetric cells x cells adjacency, e.g. the kNN connectivities).
    sample_meta : pandas.DataFrame (rows = samples, columns = covariates), optional
        The sample table; None takes the model's, else the ``obs`` columns constant within every sample (`sample_table()`).
    min_cell_frac : float, default 0.01
        A gene is clustered when it is changed (``|z|`` >= `z_min`) in at least this fraction of the tested cells.
    z_min : float, default 2.0
        The ``|z|`` at which a gene counts as changed in a cell.
    max_genes : int, default 1000
        Most genes clustered: those changed in the largest share of the cells (R: ``n.top.genes``).
    seed : int, default 1
        Seed of the shift map's relabelings and of the clustering.
    n_cores : int, default 1
        Number of threads.
    shift_map : ShiftMap, optional
        A shift map computed with ``keep_genes=True`` (``tl.shift_map()``): its per-gene evidence is used instead of computing
        the map again (then `formula`, `test` and `**map_options` are not used).
    **map_options
        Forwarded to `shift_map()`, e.g. ``min_gene_frac``, ``scale``, ``n_permutations``.

    Returns
    -------
    tuple of (cacoa.programs.GenePrograms, cacoa.shiftmap.ShiftMap)
        The programs (``programs``: program to genes; ``scores``: cells x programs; ``loadings``: genes x programs; ``genes``) and
        the shift map with its gene evidence.
    """
    from .programs import gene_programs as _programs
    if shift_map is not None:   # a map computed with its per-gene evidence
        if shift_map.genes is None:
            raise ValueError("the shift map carries no per-gene evidence: compute it with keep_genes=True")
        sm = shift_map
    else:
        from .model import resolve_model
        formula, test, sample_meta = resolve_model(formula, test, sample_meta)
        sm = globals()["shift_map"](adata, formula, test, sample_key=sample_key, group_key=group_key, graph_key=graph_key, sample_meta=sample_meta, seed=seed,
                                    n_cores=n_cores, keep_genes=True, **map_options)
    # the gene names travel with the map's evidence
    return _programs(sm.genes, cell_names=sm.cells.index, n_programs=n_programs, min_cell_frac=min_cell_frac, z_min=z_min, max_genes=max_genes, seed=seed,
                     method=method), sm


def gene_program_split_test(adata, formula, test: str | None = None, sample_key: str = "sample", group_key: str | None = "cell_type", graph_key: str = "connectivities",
                            sample_meta: pd.DataFrame | None = None, min_gene_frac: float = 0.01, layer: str | None = None, use_raw: bool = False, n_cores: int = 1, **options):
    """The split-sample test of gene programs on an AnnData object: programs found on a random half of the samples, each tested on
    the other half by the shift map on its genes (see cacoa.programs.split_test).

    Parameters
    ----------
    adata : anndata.AnnData
        The cells: raw counts in ``X`` (or `layer`, or ``adata.raw``), the sample and cell type of each cell in ``obs``.
    formula : str or Model
        Model formula over the sample table, e.g. ``"~ diagnosis + age"``, or a model from ``set_model()`` (then ``test`` and
        ``sample_meta`` come from it).
    test : str
        The tested variable: a column of the sample table, or ``"var: target vs reference"``; the halves are drawn per
        level of it.
    sample_key : str, default "sample"
        Column of ``obs`` with the sample of each cell.
    group_key : str or None, default "cell_type"
        Column of ``obs`` with a cell label (e.g. the cell type) for the per-group summaries of the map; None, or a column not in
        ``obs``, skips them.
    graph_key : str, default "connectivities"
        Key of ``obsp`` holding the cell graph (a symmetric cells x cells adjacency, e.g. the kNN connectivities).
    sample_meta : pandas.DataFrame (rows = samples, columns = covariates), optional
        The sample table; None takes the ``obs`` columns constant within every sample (`sample_table()`).
    min_gene_frac : float, default 0.01
        The genes tested: those detected in at least this fraction of all cells.
    layer : str, optional
        Key of ``layers`` holding the raw counts; None uses ``X``.
    use_raw : bool, default False
        Take the counts from ``adata.raw.X`` (overrides `layer`).
    n_cores : int, default 1
        Number of threads.
    **options
        Forwarded to cacoa.programs.split_test: ``discovery`` (the discovery samples), ``split_seed``, ``scale`` (default 0.05),
        ``n_permutations``, ``seed``, ``n_programs``, ``alpha``, ``min_cell_frac``, ``z_min``, ``max_genes``, and shift-map
        options.

    Returns
    -------
    cacoa.programs.SplitTest
        ``discovery_samples`` and ``test_samples``, the ``programs`` found on the discovery half, per program the test-half map
        in ``tests``, and the per-program ``summary``.
    """
    from .model import resolve_model
    from .programs import split_test as _split
    formula, test, sample_meta = resolve_model(formula, test, sample_meta)   # (the design is built per half inside split_test)
    meta = sample_table(adata, sample_key) if sample_meta is None else sample_meta
    counts = raw_counts(adata, layer=layer, use_raw=use_raw)
    det = np.asarray((counts > 0).mean(axis=1)).ravel(); o = np.argsort(-det, kind="stable"); gi = o[det[o] >= min_gene_frac]
    genes = [adata.var_names[i] for i in gi]
    spc = _obs_column(adata, sample_key).to_numpy()
    groups = _obs_column(adata, group_key).to_numpy() if group_key is not None and group_key in adata.obs.columns else None
    return _split(counts[gi], genes, spc, meta, formula, test, adata.obsp[graph_key], cell_names=np.asarray(adata.obs_names), groups=groups, n_cores=n_cores, **options)


def sample_space(adata, space: str = "expression", sample_key: str = "sample", group_key: str = "cell_type", sample_meta: pd.DataFrame | None = None,
                 dist: str = "cor", min_cells_per_sample: int = 10, weighting: str = "cells", distances: dict | None = None, adjust_for=None,
                 cell_types=None) -> pd.DataFrame:
    """The samples x samples distance of one sample space (R: the spaces of plotSampleDistances() and screenCovariates()).

    Parameters
    ----------
    adata : anndata.AnnData
        The cells: raw counts in ``X`` (or `layer`, or ``adata.raw``), the sample and cell type of each cell in ``obs``.
    space : {"expression", "composition"}, default "expression"
        ``"expression"``: the per-cell-type pseudobulk distances averaged over the cell types, a pair weighted in a type by
        sqrt(min(cells)) of its two samples; ``"composition"``: the Euclidean distance of the centered log-ratio coordinates of
        the cell-type counts.
    sample_key : str, default "sample"
        Column of ``obs`` with the sample of each cell.
    group_key : str, default "cell_type"
        Column of ``obs`` with the cell type of each cell.
    sample_meta : pandas.DataFrame (rows = samples, columns = covariates), optional
        The sample table; restricts the samples to its rows and supplies the `adjust_for` columns. None: all samples, and the
        per-sample ``obs`` columns for `adjust_for`.
    dist : {"cor", "l2", "l1"}, default "cor"
        Distance between the pseudobulk profiles: 1 - correlation (genes centered over the samples), Euclidean or Manhattan.
    min_cells_per_sample : int, default 10
        Fewest cells of a type in a sample for that sample to enter the type's pseudobulk (and distances).
    weighting : {"cells", "equal"}, default "cells"
        Weight of a sample pair in a cell type for ``"expression"``: sqrt of the smaller cell count, or equal.
    distances : dict of str to pandas.DataFrame (n_samples x n_samples), optional
        Per-cell-type distance matrices already computed (`sample_distances()`); None computes them.
    adjust_for : str or sequence of str, optional
        Columns (or formula terms) of the sample table regressed out of the Gower matrix (R: getSampleDistanceMatrix(adjust.for
        =); the model's variables give the distances left after the model, R's `values = "residual"`); samples with missing
        values are dropped.

    cell_types : str or sequence of str, optional
        ``space="expression"`` only: the cell types whose distances are combined; one cell type gives that type's own sample
        distance (R: ``plotSampleDistances(cell.type = ...)``). None: all cell types.

    Returns
    -------
    pandas.DataFrame (n_samples x n_samples)
        The distance matrix; ``attrs["dist"]`` records how it enters a sample map (``pl.sample_map()``): "cor" for the
        expression space's correlation distance, "l2" for a Euclidean one (the composition).
    """
    if adjust_for is not None:
        from .shifts import as_squared_distance, gower_center, hat_info, uncenter_gower
        from .screen import covariate_columns
        meta = sample_table(adata, sample_key) if sample_meta is None else sample_meta
        D = sample_space(adata, space, sample_key, group_key, meta, dist=dist, min_cells_per_sample=min_cells_per_sample, weighting=weighting, distances=distances,
                         cell_types=cell_types)
        vs = [adjust_for] if isinstance(adjust_for, str) else list(adjust_for); m = meta.loc[D.index]
        Z = pd.concat([covariate_columns(m, v) for v in vs], axis=1); ok = Z.notna().all(axis=1).to_numpy(); dt = "l2" if space == "composition" else dist
        G = gower_center(as_squared_distance(D.to_numpy()[np.ix_(ok, ok)], dt)); X = np.c_[np.ones(ok.sum()), Z[ok].to_numpy(dtype=float)]
        R = np.eye(ok.sum()) - hat_info(X).H; D2 = uncenter_gower(R @ G @ R); keep = D.index[ok]
        out = pd.DataFrame(np.sqrt(D2) if dt == "l2" else D2, index=keep, columns=keep); out.attrs["dist"] = dt
        return out
    from .composition import clr_coordinates
    from .screen import joint_distance
    counts = cell_type_counts(adata, sample_key, group_key)
    if sample_meta is not None:
        counts = counts.loc[counts.index.intersection(sample_meta.index)]
    if space == "composition" and cell_types is not None:
        raise ValueError("cell_types applies to the expression space only")
    if space == "composition":
        z = clr_coordinates(counts.loc[:, counts.sum() > 0]).to_numpy()
        D = np.sqrt(np.maximum(((z[:, None, :] - z[None, :, :]) ** 2).sum(axis=2), 0))
        out = pd.DataFrame(D, index=counts.index, columns=counts.index); out.attrs["dist"] = "l2"
        return out
    if space != "expression":
        raise ValueError("space must be 'expression' or 'composition'")
    Dl = distances if distances is not None else sample_distances(adata, sample_key, group_key, dist=dist, min_cells_per_sample=min_cells_per_sample)
    if cell_types is not None:
        ct = [cell_types] if isinstance(cell_types, str) else list(cell_types); miss = [c for c in ct if c not in Dl]
        if miss:
            raise ValueError(f"no sample distances for cell type(s) {', '.join(map(str, miss))} (absent, or too few samples with {min_cells_per_sample} cells)")
        Dl = {c: Dl[c] for c in ct}
    if sample_meta is not None:
        Dl = {k: v.loc[v.index.isin(sample_meta.index), v.index.isin(sample_meta.index)] for k, v in Dl.items()}
    out = joint_distance(Dl, {ct: counts[ct] for ct in Dl if ct in counts.columns}, weighting=weighting); out.attrs["dist"] = dist
    return out


def screen_covariates(adata, covariates=None, sample_key: str = "sample", group_key: str = "cell_type", sample_meta: pd.DataFrame | None = None,
                      mode: str = "both", adjust_for: str | None = None, test: str | None = None, summary_rows=("expression", "composition"), dist: str = "cor",
                      n_permutations: int = 199, seed: int = 1, min_cells_per_sample: int = 10, min_samples_per_type: int = 6, alpha: float = 0.05):
    """The covariate screen (R: cao$screenCovariates()): for every covariate of the sample table and cell type, the share of
    the between-sample expression variation it explains (chance-corrected R2) alone and next to the other covariates, with
    permutation p-values; summary rows for all cell types together and for the composition.

    Parameters
    ----------
    adata : anndata.AnnData
        The cells: raw counts in ``X`` (or `layer`, or ``adata.raw``), the sample and cell type of each cell in ``obs``.
    covariates : sequence of str, optional
        Columns (or formula terms) of the sample table to screen; None takes the usable ones (constant, mostly missing and
        id-like columns are excluded).
    sample_key : str, default "sample"
        Column of ``obs`` with the sample of each cell.
    group_key : str, default "cell_type"
        Column of ``obs`` with the cell type of each cell.
    sample_meta : pandas.DataFrame (rows = samples, columns = covariates), optional
        The sample table; None takes the ``obs`` columns constant within every sample (`sample_table()`).
    mode : {"both", "marginal", "partial"}, default "both"
        ``"marginal"``: each covariate alone; ``"partial"``: next to the other screened covariates; ``"both"``: both.
    adjust_for : str, optional
        Variables in every model, as ``"~ a + b"`` (columns of the sample table); they are not screened.
    test : str or Model, optional
        The tested variable (or a model, whose test is taken): covariates associated with it are flagged and kept out of the
        suggested formula.
    summary_rows : sequence of {"expression", "composition"}, default ("expression", "composition")
        Summary rows to add: all cell types together (``"all cell types"``) and the composition; an all-zero space is skipped.
    dist : {"cor", "l2", "l1"}, default "cor"
        Distance between the pseudobulk profiles: 1 - correlation (genes centered over the samples), Euclidean or Manhattan.
    n_permutations : int, default 199
        Number of relabelings for the p-values; 0 uses the analytic p-values.
    seed : int, default 1
        Seed of the relabelings.
    min_cells_per_sample : int, default 10
        Fewest cells of a type in a sample for that sample to enter the type's pseudobulk (and distances).
    min_samples_per_type : int, default 6
        Fewest samples a cell type needs to be screened.
    alpha : float, default 0.05
        Adjusted p-value threshold for counting significant cell types.

    Returns
    -------
    cacoa.screen.CovariateScreen
        The long ``table`` (R2, p, padj per cell type and covariate), the per-covariate ``global_`` p-values and the
        ``suggestion`` formula.
    """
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
    covariates, chance-corrected (R: cao$plotVariancePartition(return.table = TRUE)).

    Parameters
    ----------
    adata : anndata.AnnData
        The cells: raw counts in ``X`` (or `layer`, or ``adata.raw``), the sample and cell type of each cell in ``obs``.
    covariates : sequence of str
        Two to four columns (or formula terms) of the sample table.
    sample_key : str, default "sample"
        Column of ``obs`` with the sample of each cell.
    group_key : str, default "cell_type"
        Column of ``obs`` with the cell type of each cell.
    sample_meta : pandas.DataFrame (rows = samples, columns = covariates), optional
        The sample table; None takes the ``obs`` columns constant within every sample (`sample_table()`).
    dist : {"cor", "l2", "l1"}, default "cor"
        Distance between the pseudobulk profiles: 1 - correlation (genes centered over the samples), Euclidean or Manhattan.
    min_cells_per_sample : int, default 10
        Fewest cells of a type in a sample for that sample to enter the type's pseudobulk (and distances).

    Returns
    -------
    pandas.DataFrame (rows = cell types)
        One column per covariate (its unique fraction), ``shared`` and ``residual``; cell types with fewer than 6 samples or
        too few df are left out.
    """
    from .screen import variance_partition as _vp
    meta = sample_table(adata, sample_key) if sample_meta is None else sample_meta
    Dl = sample_distances(adata, sample_key, group_key, dist=dist, min_cells_per_sample=min_cells_per_sample); out = {}
    for ct, D in Dl.items():
        D = D.loc[D.index.isin(meta.index), D.index.isin(meta.index)]
        r = _vp(D, meta, list(covariates), dist=dist) if len(D) >= 6 else None
        if r is not None:
            out[ct] = r
    return pd.DataFrame(out).T
