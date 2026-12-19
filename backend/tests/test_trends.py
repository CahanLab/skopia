"""Pure trend helpers: projection onto drawn lines, points along an axis,
profiles, scaling and template matching (skopia/trends.py)."""
import numpy as np
import pytest

from skopia import trends


def _old_loop(line_points, coords):
    """The adaptor's projection before it was vectorised, kept as the reference."""
    line_pts = np.array(line_points, dtype=float)
    seg = np.sqrt(np.sum(np.diff(line_pts, axis=0) ** 2, axis=1))
    cum = np.concatenate([[0], np.cumsum(seg)])
    total = cum[-1]
    pos = np.zeros(len(coords))
    dist = np.zeros(len(coords))
    for i, p in enumerate(coords):
        best, best_pos = np.inf, 0.0
        for j in range(len(line_pts) - 1):
            p1, p2 = line_pts[j], line_pts[j + 1]
            v = p2 - p1
            l2 = np.dot(v, v)
            t = 0.0 if l2 < 1e-12 else max(0, min(1, np.dot(p - p1, v) / l2))
            d = np.sqrt(np.sum((p - (p1 + t * v)) ** 2))
            if d < best:
                best = d
                best_pos = (cum[j] + t * seg[j]) / total if total > 1e-12 else 0.0
        pos[i], dist[i] = best_pos, best
    return pos, dist


def test_projection_matches_the_old_loop():
    rng = np.random.default_rng(0)
    coords = rng.normal(size=(300, 2)) * 3
    line = [[-4, -1], [-2, 1.5], [0, 0], [1, 2], [2.5, -1], [3, 0.5], [4.5, 1]]
    pos, dist, _ = trends.project_onto_polyline(np.array(line), coords)
    ref_pos, ref_dist = _old_loop(line, coords)
    np.testing.assert_allclose(pos, ref_pos, atol=1e-9)
    np.testing.assert_allclose(dist, ref_dist, atol=1e-9)


def test_signed_distance_sides_of_an_open_line():
    line = np.array([[0.0, 0.0], [10.0, 0.0]])          # drawn left to right
    coords = np.array([[5.0, 2.0], [5.0, -3.0]])
    _, dist, signed = trends.project_onto_polyline(line, coords)
    np.testing.assert_allclose(dist, [2.0, 3.0])
    assert signed[0] == pytest.approx(2.0)              # left of the direction of drawing
    assert signed[1] == pytest.approx(-3.0)


def test_signed_distance_inside_a_closed_square_is_negative():
    square = np.array([[0.0, 0.0], [4.0, 0.0], [4.0, 4.0], [0.0, 4.0], [0.0, 0.0]])
    coords = np.array([[2.0, 1.0], [2.0, 6.0]])
    _, dist, signed = trends.project_onto_polyline(square, coords, closed=True)
    np.testing.assert_allclose(dist, [1.0, 2.0])
    assert signed[0] == pytest.approx(-1.0)
    assert signed[1] == pytest.approx(2.0)


def test_closed_shape_drawn_without_repeating_the_first_point_is_closed():
    # The browser's closed shapes need not repeat the first vertex.
    square = np.array([[0.0, 0.0], [4.0, 0.0], [4.0, 4.0], [0.0, 4.0]])
    _, dist, signed = trends.project_onto_polyline(square, np.array([[-1.0, 2.0]]), closed=True)
    assert dist[0] == pytest.approx(1.0)                  # nearest is the closing edge
    assert signed[0] == pytest.approx(1.0)


def test_degenerate_line_gives_zero_position_and_nan_distance():
    pos, dist, signed = trends.project_onto_polyline(np.array([[1.0, 1.0]]), np.zeros((3, 2)))
    assert np.all(pos == 0)
    assert np.all(np.isnan(dist)) and np.all(np.isnan(signed))


# ---------------------------------------------------------------------------
# Points along x
# ---------------------------------------------------------------------------

def test_window_points_hold_the_fraction_and_cover_the_ends():
    rng = np.random.default_rng(0)
    x = rng.uniform(0, 5, size=1000)
    pts = trends.window_points(x, n_points=50, fraction=0.1)
    assert pts.W.shape == (1000, 50)
    assert np.all(pts.n_cells == 100)
    order = np.argsort(x)
    first = set(np.flatnonzero(pts.W[:, 0].toarray().ravel()))
    last = set(np.flatnonzero(pts.W[:, -1].toarray().ravel()))
    assert first == set(order[:100].tolist())
    assert last == set(order[-100:].tolist())
    assert np.all(np.diff(pts.x) >= 0)                   # medians rise with the window
    assert pts.lo[0] == x.min() and pts.hi[-1] == x.max()
    assert pts.labels is None


def test_window_points_collapse_when_there_are_fewer_starts_than_points():
    pts = trends.window_points(np.arange(10.0), n_points=50, fraction=0.5)
    assert pts.W.shape[1] == 6                            # starts 0..5, each once
    assert np.all(pts.n_cells == 5)


def test_cells_without_a_position_belong_to_no_point():
    x = np.array([0.0, 1.0, np.nan, 2.0, 3.0])
    for pts in (trends.window_points(x, 3, 0.5), trends.bin_points(x, 2, 'width'), trends.bin_points(x, 2, 'cells')):
        assert pts.W[2].nnz == 0
        assert int(pts.n_cells.sum()) >= 4


def test_bin_points_width_and_cells():
    x = np.array([0.0, 0.1, 0.2, 0.3, 9.0, 9.5, 10.0])
    width = trends.bin_points(x, n_bins=5, spacing='width')
    assert width.W.shape[1] == 2                          # the three empty bins are dropped
    assert width.n_cells.tolist() == [4, 3]                # the top edge is inclusive
    cells = trends.bin_points(np.arange(23.0), n_bins=5, spacing='cells')
    assert cells.n_cells.max() - cells.n_cells.min() <= 1
    assert int(cells.n_cells.sum()) == 23
    flat = trends.bin_points(np.ones(6), n_bins=4, spacing='width')
    assert flat.n_cells.tolist() == [6]


def test_group_points_keep_the_given_order():
    labels = np.array(['E13.5', 'E9.5', 'E13.5', 'other', 'E9.5', 'E9.5'])
    pts = trends.group_points(labels, ['E9.5', 'E13.5', 'absent'])
    assert pts.labels == ['E9.5', 'E13.5']
    assert pts.n_cells.tolist() == [3, 2]
    assert pts.W[3].nnz == 0                              # an unlisted label is in no point
    assert np.all(np.isnan(pts.x))


def test_point_means_equal_numpy_on_dense_and_sparse():
    from scipy.sparse import csr_matrix
    rng = np.random.default_rng(1)
    X = rng.poisson(1.0, size=(60, 4)).astype(np.float32)
    pts = trends.bin_points(rng.uniform(size=60), n_bins=3, spacing='cells')
    for M in (X, csr_matrix(X)):
        mean, sd, n = trends.point_means(pts.W, M)
        for k in range(3):
            cells = np.flatnonzero(pts.W[:, k].toarray().ravel())
            np.testing.assert_allclose(mean[k], X[cells].mean(axis=0), rtol=1e-6)
            np.testing.assert_allclose(sd[k], X[cells].std(axis=0, ddof=1), rtol=1e-5)
            assert n[k] == len(cells)


def test_point_means_sd_is_nan_for_a_single_cell():
    pts = trends.group_points(np.array(['a', 'b', 'b']), ['a', 'b'])
    _, sd, _ = trends.point_means(pts.W, np.array([[1.0], [2.0], [4.0]]))
    assert np.isnan(sd[0, 0]) and sd[1, 0] == pytest.approx(np.sqrt(2.0))


# ---------------------------------------------------------------------------
# Scaling
# ---------------------------------------------------------------------------

def test_scale_series_maps_bands_affinely():
    v = np.array([[1.0, 3.0, np.nan, 5.0]])
    for mode in ('values', 'minmax', 'zscore'):
        scaled, slope, offset = trends.scale_series(v, mode)
        np.testing.assert_allclose(scaled, v * slope[:, None] + offset[:, None])
        assert np.isnan(scaled[0, 2])
    mm, _, _ = trends.scale_series(v, 'minmax')
    np.testing.assert_allclose(mm[0, [0, 1, 3]], [0.0, 0.5, 1.0])
    z, _, _ = trends.scale_series(v, 'zscore')
    assert np.nanmean(z) == pytest.approx(0.0) and np.nanstd(z) == pytest.approx(1.0)


def test_scale_series_flat_rows():
    flat = np.array([[2.0, 2.0, 2.0], [np.nan, np.nan, np.nan]])
    mm, _, _ = trends.scale_series(flat, 'minmax')
    assert np.allclose(mm[0], 0.5) and np.all(np.isnan(mm[1]))
    z, _, _ = trends.scale_series(flat, 'zscore')
    assert np.allclose(z[0], 0.0)


def test_defaults_name_every_param():
    assert trends.DEFAULTS['binning'] == 'window'
    assert trends.DEFAULTS['n_points'] == 50 and trends.DEFAULTS['window_fraction'] == 0.1
    assert trends.DEFAULTS['min_cells'] == 10 and trends.DEFAULTS['y_scale'] == 'minmax'
    assert set(trends.DEFAULTS) == set(trends.PARAM_KEYS)
