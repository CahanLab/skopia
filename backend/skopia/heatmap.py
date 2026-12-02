"""Heatmap data computation for Skopia.

Standalone module for computing expression heatmap matrices with cell ordering,
binning, gene grouping, and normalization.

Rollback: delete this file and remove the /api/heatmap route from routes.py.
"""

import numpy as np
from typing import Any, TYPE_CHECKING

CELL_ORDERINGS = (
    "none",
    "category",
    "line_position",
    "line_distance",
    "category_then_position",
    "similarity",
    "category_then_similarity",
)

# A gene-set aggregate row is scored as the Display panel colours the
# embedding by the set (adaptor._aggregate_gene_set_scores / UCell); the
# option names and defaults are the Display's (config.yaml `display:`).
GENE_SET_SCORING_METHODS = ("mean", "ucell")
# Orderings that lay the cells out in contiguous blocks of an .obs column.
CATEGORY_ORDERINGS = ("category", "category_then_position", "category_then_similarity")
GENE_SET_PER_GENE_NORMS = ("none", "zscore_mad", "zscore_sd", "minmax", "rank")
GENE_SET_AGGREGATIONS = ("mean", "median", "sum", "max")

# Average linkage needs the full condensed distance matrix (n²/2 doubles:
# 100 MB at 5k cells, 40 GB at 100k), so above this many cells the cells
# are first collapsed to k-means centroids and the centroids are clustered.
SIMILARITY_EXACT_MAX_CELLS = 5000
SIMILARITY_CENTROIDS = 500

if TYPE_CHECKING:
    from skopia.adaptor import DataAdaptor


def compute_heatmap_data(
    adaptor: "DataAdaptor",
    genes: list[str],
    gene_set_groups: list[dict[str, Any]] | None = None,
    aggregate_gene_sets: bool = False,
    cell_ordering: str = "none",
    obs_column: str | None = None,
    line_name: str | None = None,
    gene_ordering: str = "as_provided",
    n_bins: int = 0,
    transform: str | None = None,
    cell_indices: list[int] | None = None,
    groups: list[str] | None = None,
    gene_set_scoring_method: str = "mean",
    gene_set_per_gene_norm: str = "zscore_mad",
    gene_set_per_gene_clip: float = 1.0,
    gene_set_aggregation: str = "mean",
    group_columns: bool = False,
    scale_rows: bool = True,
    then_by: list[str] | None = None,
) -> dict[str, Any]:
    """Compute expression heatmap matrix.

    Args:
        adaptor: DataAdaptor instance
        genes: List of gene names to include
        gene_set_groups: Gene set grouping: [{"name": "set1", "genes": ["g1", "g2"]}, ...];
            a set may carry ``genes_down``, which only a UCell aggregate reads
        aggregate_gene_sets: If True, each row is one gene set's score instead of per-gene
            rows, scored like the embedding colour: ``gene_set_scoring_method``
            (``mean`` pipeline or ``ucell``), then for the mean pipeline
            ``gene_set_per_gene_norm`` (with ``gene_set_per_gene_clip`` for
            minmax) and ``gene_set_aggregation`` across genes. Per-gene
            statistics are over every cell, so the row is the embedding's
            score for the plotted cells.
        group_columns: One column per group of a category ordering: the mean
            over the group's cells of each row (an aggregate row's per-cell
            score, or a gene's expression), instead of cells or bins.
            ``n_bins`` does not apply. Needs a category ordering.
        scale_rows: Rescale each row to 0..1 (the default). False sends the
            values themselves (e.g. group means of a set's score) on one
            scale, with ``value_range`` giving its ends; row ordering is
            computed on the scaled rows either way.
        cell_ordering: "none", "category", "line_position", "line_distance",
            "category_then_position", "similarity" (average-linkage clustering
            of the cells on the selected genes, in dendrogram leaf order) or
            "category_then_similarity" (the same inside each category block)
                       or "category_then_position"
        obs_column: Obs column name for category-based ordering
        line_name: Line name for position/distance-based ordering
        gene_ordering: "as_provided", "peak_position" (where each row's
            normalised profile peaks) or "similarity" (average-linkage
            clustering of the normalised profiles, in dendrogram leaf
            order); both stay within gene-set groups when rows are grouped
        n_bins: Number of bins to average cells into (0 = no binning)
        transform: Optional "log1p" transformation
        cell_indices: Optional subset of cell indices
        groups: Labels of ``obs_column`` to keep, as the dot plot's ``groups``:
            other cells are dropped whatever the ordering, and a category
            ordering lays the blocks out in this order. Needs ``obs_column``.
        then_by: More label columns to group by, nested inside ``obs_column``
            in this order (cluster, then sample): a block per combination
            that has cells, the first column outermost. Each column group
            then carries ``levels`` (its label per column) and the result
            ``group_levels`` (the columns). Needs a category ordering.

    Returns:
        Dictionary with matrix, row_labels, row_groups, column_groups, n_bins,
        n_cells, and n_genes_hidden (how many requested genes the active .var
        gene mask removed).
    """
    adata = adaptor.adata

    _check_gene_set_scoring(gene_set_scoring_method, gene_set_per_gene_norm, gene_set_per_gene_clip,
                            gene_set_aggregation)
    if cell_ordering not in CELL_ORDERINGS:
        raise ValueError(
            f"cell_ordering must be one of {', '.join(CELL_ORDERINGS)}, got {cell_ordering!r}"
        )
    if group_columns and (cell_ordering not in CATEGORY_ORDERINGS or not obs_column):
        raise ValueError(
            "group_columns needs the cells grouped by an .obs column: "
            f"cell_ordering one of {', '.join(CATEGORY_ORDERINGS)} and an obs_column"
        )
    if then_by and (cell_ordering not in CATEGORY_ORDERINGS or not obs_column):
        raise ValueError(
            "then_by needs the cells grouped by an .obs column: "
            f"cell_ordering one of {', '.join(CATEGORY_ORDERINGS)} and an obs_column"
        )
    then_by = adaptor._then_by_columns(obs_column, then_by)
    if gene_ordering not in ("as_provided", "peak_position", "similarity"):
        raise ValueError(
            f"gene_ordering must be 'as_provided', 'peak_position' or 'similarity', got {gene_ordering!r}"
        )

    # Filter to valid genes, then to the ones the active .var gene mask
    # leaves visible — the heatmap draws what the Gene Panel shows, so a
    # masked gene must not appear as a row.
    valid_genes = [g for g in genes if g in adata.var.index]
    valid_genes, n_genes_hidden = adaptor._filter_to_visible(valid_genes)
    if not valid_genes:
        return {
            "matrix": [],
            "row_labels": [],
            "row_groups": [],
            "column_groups": [],
            "n_bins": 0,
            "n_cells": 0,
            "n_genes_hidden": n_genes_hidden,
            "cell_ordering_method": None,
            "group_columns": bool(group_columns),
            "scale_rows": bool(scale_rows),
            "value_range": [0.0, 1.0],
            "then_by": list(then_by),
            "group_levels": None,
        }

    # Data source
    adata_src = adaptor.normalized_adata if transform == "log1p" else adata

    # Cell subset
    if cell_indices is not None:
        cell_idx = np.array(cell_indices, dtype=int)
    else:
        cell_idx = np.arange(adata.n_obs)
    if groups is not None:
        cell_idx = _keep_groups(adata, cell_idx, obs_column, groups)
        groups = list(dict.fromkeys(str(g) for g in groups))

    # Cell ordering
    ordered_idx, col_groups = _order_cells(
        adaptor, cell_idx, cell_ordering, obs_column, line_name, category_order=groups, then_by=then_by
    )
    grouping = {"then_by": list(then_by), "group_levels": [obs_column, *then_by] if col_groups else None}

    # Extract expression matrix (ordered_cells x genes)
    gene_col_indices = [adata_src.var.index.get_loc(g) for g in valid_genes]
    X = adata_src.X
    if hasattr(X, "toarray"):
        expr = X[ordered_idx][:, gene_col_indices].toarray().astype(np.float64)
    else:
        expr = np.array(X[ordered_idx][:, gene_col_indices], dtype=np.float64)

    n_cells = expr.shape[0]

    # Cell similarity: a permutation of the cells on the matrix as drawn,
    # before binning so each bin averages cells that resemble each other.
    # The category variant moves cells only within their block, like the
    # gene orderings within gene-set groups.
    cell_ordering_method = None
    # Skipped under group_columns: one column per group makes the order
    # inside a group irrelevant.
    if not group_columns and (
        cell_ordering == "similarity" or (cell_ordering == "category_then_similarity" and col_groups)
    ):
        perm, cell_ordering_method = _similarity_order_cells(expr, col_groups)
        expr = expr[perm]
        ordered_idx = ordered_idx[perm]

    # Gene set aggregation
    if aggregate_gene_sets and gene_set_groups:
        expr, row_labels, row_groups = _aggregate_gene_sets(
            adaptor, ordered_idx, valid_genes, gene_set_groups, transform=transform,
            scoring_method=gene_set_scoring_method, per_gene_norm=gene_set_per_gene_norm,
            per_gene_clip=gene_set_per_gene_clip, aggregation=gene_set_aggregation,
        )
    else:
        row_labels = list(valid_genes)
        row_groups = _label_genes_by_set(valid_genes, gene_set_groups)

    # Bin cells, or collapse each group to one column
    effective_bins = n_cells
    if group_columns:
        expr, col_groups = _group_columns(expr, col_groups)
        effective_bins = len(col_groups)
    elif n_bins > 0 and n_cells > n_bins:
        expr, col_groups = _bin_cells(expr, n_bins, col_groups, n_cells)
        effective_bins = n_bins

    # Transpose to (genes x bins)
    mat = expr.T

    # Handle empty matrix
    if mat.size == 0:
        return {
            "matrix": [],
            "row_labels": row_labels,
            "row_groups": row_groups,
            "column_groups": col_groups,
            "n_bins": effective_bins,
            "n_cells": n_cells,
            "n_genes_hidden": n_genes_hidden,
            "cell_ordering_method": None,
            "group_columns": bool(group_columns),
            "scale_rows": bool(scale_rows),
            "value_range": [0.0, 1.0],
            **grouping,
        }

    # Per-row min-max normalization. The raw matrix is kept for
    # scale_rows=False; orderings below always use the scaled rows, so
    # switching the display does not reorder the plot.
    raw = mat
    rmin = np.nanmin(mat, axis=1, keepdims=True)
    rmax = np.nanmax(mat, axis=1, keepdims=True)
    rng = rmax - rmin
    rng[rng == 0] = 1
    mat = (mat - rmin) / rng

    # Gene ordering. Both orderings respect gene-set groups when the rows
    # are grouped (and not aggregated into one row per set): a gene never
    # leaves its set, it only moves within it.
    if gene_ordering != "as_provided" and mat.shape[1] > 0 and mat.shape[0] > 1:
        if gene_ordering == "peak_position":
            peaks = np.argmax(mat, axis=1)
            order_fn = lambda idx: np.argsort(peaks[idx], kind="stable")  # noqa: E731
        else:
            order_fn = lambda idx: _similarity_order(mat[idx])  # noqa: E731
        if (
            row_groups
            and any(g is not None for g in row_groups)
            and not aggregate_gene_sets
        ):
            order = _order_within_groups(order_fn, row_groups)
        else:
            order = np.asarray(order_fn(np.arange(mat.shape[0])), dtype=int)
        mat = mat[order]
        raw = raw[order]
        row_labels = [row_labels[i] for i in order]
        if row_groups:
            row_groups = [row_groups[i] for i in order]

    value_range = [0.0, 1.0]
    if not scale_rows:
        mat = raw
        finite = raw[np.isfinite(raw)]
        if finite.size:
            value_range = [round(float(finite.min()), 4), round(float(finite.max()), 4)]

    # Serialize
    matrix_out = []
    for row in mat:
        matrix_out.append(
            [round(float(v), 4) if not np.isnan(v) else 0.0 for v in row]
        )

    return {
        "matrix": matrix_out,
        "row_labels": row_labels,
        "row_groups": row_groups,
        "column_groups": col_groups,
        "n_bins": effective_bins,
        "n_cells": n_cells,
        "n_genes_hidden": n_genes_hidden,
        "cell_ordering_method": cell_ordering_method,
        "group_columns": bool(group_columns),
        "scale_rows": bool(scale_rows),
        "value_range": value_range,
        **grouping,
    }


# ---------------------------------------------------------------------------
# Cell ordering helpers
# ---------------------------------------------------------------------------


def _keep_groups(adata, cell_idx: np.ndarray, obs_column: str | None, groups: list[str]) -> np.ndarray:
    """The cells of ``cell_idx`` whose ``obs_column`` label is in ``groups``."""
    if not obs_column:
        raise ValueError("groups needs an obs_column to choose the groups from")
    if obs_column not in adata.obs.columns:
        raise ValueError(f"Column '{obs_column}' not found in .obs")
    wanted = [str(g) for g in groups]
    if not wanted:
        raise ValueError("groups must name at least one label, or be null for all of them")
    labels = adata.obs[obs_column].astype(str).to_numpy()
    present = set(labels)
    unknown = [g for g in wanted if g not in present]
    if unknown:
        raise ValueError(f"groups: {', '.join(repr(g) for g in unknown)} not in column '{obs_column}'")
    return cell_idx[np.isin(labels[cell_idx], wanted)]


#: Joins the labels of a nested group into its name ("stem | s1"). Labels may
#: contain it, so readers take the parts from ``levels``, never by splitting.
GROUP_SEPARATOR = " | "


def level_order(column, labels: np.ndarray) -> list[str]:
    """The order one grouping column lays its labels out in: its categories
    for a categorical, sorted for anything else. ``labels`` are the plotted
    cells' labels as strings; one outside the categories (a missing value
    reads 'nan') goes after them."""
    import pandas as pd  # noqa: PLC0415

    present = set(labels.tolist())
    if isinstance(column.dtype, pd.CategoricalDtype):
        cats = [str(c) for c in column.cat.categories]
        return cats + sorted(present - set(cats))
    return sorted(present)


def nested_codes(level_values: list[np.ndarray], level_orders: list[list[str]]) -> tuple[list[tuple[str, ...]], np.ndarray]:
    """Group cells by several label arrays at once, the first outermost.

    Returns the combinations that have cells, ordered by ``level_orders``
    (every label of the first level before the next one moves), and each
    cell's index into them; -1 for a cell with a label outside a level's
    order.
    """
    import pandas as pd  # noqa: PLC0415

    n = len(level_values[0])
    key = np.zeros(n, dtype=np.int64)
    valid = np.ones(n, dtype=bool)
    for values, order in zip(level_values, level_orders):
        order = list(dict.fromkeys(str(o) for o in order))
        codes = pd.Categorical(np.asarray(values).astype(str), categories=order).codes.astype(np.int64)
        valid &= codes >= 0
        key = key * max(len(order), 1) + np.where(codes >= 0, codes, 0)
    uniq, inverse = np.unique(key[valid], return_inverse=True)
    out = np.full(n, -1, dtype=np.int64)
    out[valid] = inverse
    combos: list[tuple[str, ...]] = []
    for k in uniq.tolist():
        parts: list[str] = []
        for order in reversed(level_orders):
            order = list(dict.fromkeys(str(o) for o in order))
            k, r = divmod(k, max(len(order), 1))
            parts.append(order[r])
        combos.append(tuple(reversed(parts)))
    return combos, out


def _category_codes(adata, cell_idx, obs_column, category_order=None, then_by=None):
    """(group names, per-cell codes, levels) for the cells. Groups follow
    ``category_order`` when given, else the column's own order (its
    categories; sorted for a string column), with each ``then_by`` column
    nested inside in its own order. ``levels`` is each group's label per
    column, or None without ``then_by``. A cell outside every group has
    code -1."""
    columns = [obs_column, *(then_by or [])]
    values = [adata.obs[c].astype(str).to_numpy()[cell_idx] for c in columns]
    orders = [level_order(adata.obs[c], v) for c, v in zip(columns, values)]
    if category_order is not None:
        orders[0] = [str(c) for c in category_order]
    combos, codes = nested_codes(values, orders)
    names = [GROUP_SEPARATOR.join(c) for c in combos]
    return names, codes, ([list(c) for c in combos] if then_by else None)


def _blocks(names, levels, codes, order):
    """(cells in block order, column groups) for a sort ``order`` that put
    equal codes together and the cells without a group (code -1, keyed last
    by the caller) at the end."""
    sorted_codes = codes[order]
    counts = np.bincount(sorted_codes[sorted_codes >= 0], minlength=len(names))
    groups = []
    pos = 0
    for ci, name in enumerate(names):
        cnt = int(counts[ci])
        if cnt > 0:
            group = {"name": str(name), "start": pos, "size": cnt}
            if levels is not None:
                group["levels"] = levels[ci]
            groups.append(group)
            pos += cnt
    return groups


def _order_cells(
    adaptor: "DataAdaptor",
    cell_idx: np.ndarray,
    ordering: str,
    obs_column: str | None,
    line_name: str | None,
    category_order: list[str] | None = None,
    then_by: list[str] | None = None,
) -> tuple[np.ndarray, list[dict]]:
    """Compute cell ordering and return (ordered_indices, column_groups)."""
    if ordering == "none":
        return cell_idx, []

    if ordering in ("category", "category_then_similarity") and obs_column:
        return _order_by_category(adaptor.adata, cell_idx, obs_column, category_order, then_by)

    if ordering in ("line_position", "line_distance") and line_name:
        return _order_by_line(
            adaptor, cell_idx, line_name, use_distance=(ordering == "line_distance")
        )

    if ordering == "category_then_position" and obs_column and line_name:
        return _order_category_then_position(
            adaptor, cell_idx, obs_column, line_name, category_order, then_by
        )

    return cell_idx, []


def _order_by_category(adata, cell_idx, obs_column, category_order=None, then_by=None):
    if obs_column not in adata.obs.columns:
        return cell_idx, []

    names, codes, levels = _category_codes(adata, cell_idx, obs_column, category_order, then_by)
    # Cells without a group sort last, so the blocks start at column 0.
    order = np.argsort(np.where(codes < 0, len(names), codes), kind="stable")
    return cell_idx[order], _blocks(names, levels, codes, order)


def _project(adaptor, line):
    """(positions, distances) for every cell, against this line's own axes.

    The adaptor projects onto the two .obsm columns the line was drawn
    against, which is not necessarily columns 0/1.
    """
    pts = line.get("smoothedPoints") or line.get("points") or []
    coords = adaptor._line_view_coords(line)
    return adaptor._project_cells_onto_line(pts, coords)


def _order_by_line(adaptor, cell_idx, line_name, use_distance):
    line = _find_line(adaptor, line_name)
    if line is None:
        return cell_idx, []

    positions, distances = _project(adaptor, line)
    all_vals = distances if use_distance else positions
    order = np.argsort(all_vals[cell_idx], kind="stable")
    return cell_idx[order], []


def _order_category_then_position(adaptor, cell_idx, obs_column, line_name, category_order=None, then_by=None):
    adata = adaptor.adata
    if obs_column not in adata.obs.columns:
        return cell_idx, []

    line = _find_line(adaptor, line_name)
    if line is None:
        return _order_by_category(adata, cell_idx, obs_column, category_order, then_by)

    names, codes, levels = _category_codes(adata, cell_idx, obs_column, category_order, then_by)
    positions, _ = _project(adaptor, line)
    subset_pos = positions[cell_idx]

    order = np.lexsort((subset_pos, np.where(codes < 0, len(names), codes)))
    return cell_idx[order], _blocks(names, levels, codes, order)


def _find_line(adaptor, line_name):
    for dl in adaptor.get_lines():
        if dl.get("name") == line_name:
            return dl
    return None


# ---------------------------------------------------------------------------
# Gene grouping helpers
# ---------------------------------------------------------------------------


def _check_gene_set_scoring(scoring_method, per_gene_norm, per_gene_clip, aggregation) -> None:
    if scoring_method not in GENE_SET_SCORING_METHODS:
        raise ValueError(f"gene_set_scoring_method must be one of {', '.join(GENE_SET_SCORING_METHODS)}, "
                         f"got {scoring_method!r}")
    if per_gene_norm not in GENE_SET_PER_GENE_NORMS:
        raise ValueError(f"gene_set_per_gene_norm must be one of {', '.join(GENE_SET_PER_GENE_NORMS)}, "
                         f"got {per_gene_norm!r}")
    if aggregation not in GENE_SET_AGGREGATIONS:
        raise ValueError(f"gene_set_aggregation must be one of {', '.join(GENE_SET_AGGREGATIONS)}, "
                         f"got {aggregation!r}")
    clip = float(per_gene_clip)
    if not 0.0 <= clip < 50.0:
        raise ValueError(f"gene_set_per_gene_clip must be a percentile in [0, 50), got {per_gene_clip!r}")


def _aggregate_gene_sets(adaptor, cells, visible_genes, gene_set_groups, *, transform,
                         scoring_method, per_gene_norm, per_gene_clip, aggregation):
    """One row per gene set: its per-cell score over every cell, as the
    embedding colours by it, read at ``cells`` (the plotted cells in plot
    order). Only the set's genes that are rows (present, not masked) count;
    a UCell score also counts the set's visible down genes. Returns
    (cells × sets, labels, groups)."""
    visible = set(visible_genes)
    src = adaptor.normalized_adata.X if transform == "log1p" else adaptor.adata.X
    rows, labels, groups = [], [], []

    for gs in gene_set_groups:
        up = [g for g in dict.fromkeys(gs["genes"]) if g in visible]
        if not up:
            continue
        if scoring_method == "ucell":
            down_known = [g for g in dict.fromkeys(gs.get("genes_down") or []) if g in adaptor.adata.var.index]
            down, _ = adaptor._filter_to_visible(down_known)
            scores = adaptor.ucell_scores(up, down)
        else:
            scores = adaptor._aggregate_gene_set_scores(
                up, src, per_gene_norm=per_gene_norm, per_gene_clip=float(per_gene_clip), aggregation=aggregation,
            )
        rows.append(np.asarray(scores, dtype=np.float64)[cells])
        labels.append(gs["name"])
        groups.append(gs["name"])

    if not rows:
        return np.zeros((len(cells), 0)), [], []
    return np.column_stack(rows), labels, groups


def _label_genes_by_set(gene_names, gene_set_groups):
    """Map each gene to its gene set name (first match)."""
    if not gene_set_groups:
        return [None] * len(gene_names)
    g2s: dict[str, str] = {}
    for gs in gene_set_groups:
        for g in gs["genes"]:
            if g not in g2s:
                g2s[g] = gs["name"]
    return [g2s.get(g) for g in gene_names]


# ---------------------------------------------------------------------------
# Binning
# ---------------------------------------------------------------------------


def _group_columns(expr, col_groups):
    """One row per group (the mean over its cells, which the category
    ordering made contiguous); expr is (cells, rows)."""
    out = np.zeros((len(col_groups), expr.shape[1]))
    for i, g in enumerate(col_groups):
        out[i] = np.nanmean(expr[g["start"]:g["start"] + g["size"]], axis=0)
    return out, [{**g, "start": i, "size": 1} for i, g in enumerate(col_groups)]


def _bin_cells(expr, n_bins, col_groups, n_cells):
    """Bin cells by averaging. expr is (cells, genes)."""
    edges = np.linspace(0, n_cells, n_bins + 1, dtype=int)
    binned = np.zeros((n_bins, expr.shape[1]))
    for i in range(n_bins):
        s, e = edges[i], edges[i + 1]
        if e > s:
            binned[i] = np.nanmean(expr[s:e], axis=0)

    if col_groups:
        adj = []
        for g in col_groups:
            bs = int(g["start"] / n_cells * n_bins)
            be = int((g["start"] + g["size"]) / n_cells * n_bins)
            adj.append({**g, "start": bs, "size": max(1, be - bs)})
        return binned, adj

    return binned, col_groups


# ---------------------------------------------------------------------------
# Gene sorting
# ---------------------------------------------------------------------------


def _similarity_order(rows: np.ndarray) -> np.ndarray:
    """Dendrogram leaf order of the rows (average linkage, euclidean).

    The rows are already min-max normalised per gene, so euclidean distance
    compares profile *shape* rather than expression level; NaN (a gene with
    no expression in any bin) is treated as 0. Fewer than three rows have
    nothing to cluster and keep their order.
    """
    n = rows.shape[0]
    if n < 3:
        return np.arange(n)
    from scipy.cluster.hierarchy import leaves_list, linkage  # noqa: PLC0415

    clean = np.nan_to_num(np.asarray(rows, dtype=np.float64), nan=0.0)
    return np.asarray(leaves_list(linkage(clean, method="average", metric="euclidean")), dtype=int)


def _scale_per_gene(expr: np.ndarray) -> np.ndarray:
    """Each gene to its own 0–1 range over the cells, so a highly expressed
    gene does not dominate the distance; NaN as 0."""
    x = np.nan_to_num(np.asarray(expr, dtype=np.float64), nan=0.0)
    lo = x.min(axis=0, keepdims=True)
    rng = x.max(axis=0, keepdims=True) - lo
    rng[rng == 0] = 1
    return (x - lo) / rng


def _similarity_order_cells(expr: np.ndarray, col_groups: list[dict]) -> tuple[np.ndarray, str]:
    """Permutation of the rows of ``expr`` (cells × genes) by similarity,
    within each column group when there are any; with the method used
    (``exact`` leaf order, or ``centroids`` when a block is over the cap)."""
    feats = _scale_per_gene(expr)
    blocks = [(g["start"], g["start"] + g["size"]) for g in col_groups] or [(0, feats.shape[0])]
    perm = np.arange(feats.shape[0])
    method = "exact"
    for s, e in blocks:
        local, m = _similarity_order_block(feats[s:e])
        perm[s:e] = s + local
        if m == "centroids":
            method = m
    return perm, method


def _similarity_order_block(feats: np.ndarray) -> tuple[np.ndarray, str]:
    n = feats.shape[0]
    if n <= SIMILARITY_EXACT_MAX_CELLS:
        return _similarity_order(feats), "exact"

    # scikit-learn (a scanpy dependency) rather than scipy's kmeans2: its
    # k-means++ init is vectorised (scipy's took a minute at 60k cells) and
    # it never leaves a centroid empty.
    from sklearn.cluster import KMeans  # noqa: PLC0415

    k = min(SIMILARITY_CENTROIDS, n)
    km = KMeans(n_clusters=k, n_init=1, random_state=0).fit(feats)
    centroids, labels = km.cluster_centers_, km.labels_
    present = np.flatnonzero(np.bincount(labels, minlength=k) > 0)
    leaf = present[_similarity_order(centroids[present])]
    out: list[np.ndarray] = []
    for pos, c in enumerate(leaf):
        members = np.flatnonzero(labels == c)
        # Order a block's cells along the axis towards the next block (the
        # last block continues the axis from the previous one) so the join
        # between neighbouring blocks is between their nearest cells.
        if pos + 1 < len(leaf):
            axis = centroids[leaf[pos + 1]] - centroids[c]
        elif pos > 0:
            axis = centroids[c] - centroids[leaf[pos - 1]]
        else:
            axis = None
        if axis is not None and members.size > 1 and np.any(axis):
            members = members[np.argsort(feats[members] @ axis, kind="stable")]
        out.append(members)
    return np.concatenate(out), "centroids"


def _order_within_groups(order_fn, row_groups):
    """Apply ``order_fn`` (positions → permutation of them) inside each gene
    set group, keeping the groups in first-appearance order."""
    seen: set[str | None] = set()
    group_order: list[str | None] = []
    for g in row_groups:
        if g not in seen:
            seen.add(g)
            group_order.append(g)

    result: list[int] = []
    for gname in group_order:
        group_indices = np.array([i for i, g in enumerate(row_groups) if g == gname], dtype=int)
        result.extend(int(i) for i in group_indices[np.asarray(order_fn(group_indices), dtype=int)])

    return np.array(result, dtype=int)
