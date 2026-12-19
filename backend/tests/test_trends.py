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
