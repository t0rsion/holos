"""Tests for the ripser.py-compatible ``holos_tda.ripser`` function.

Run with pytest. The module is skipped without numpy. SciPy and ripser.py
parts are skipped when those packages are missing.
"""

import itertools
import math
import sys

import pytest

import holos_tda
from holos_tda import ripser_compat

np = pytest.importorskip("numpy")

KEYS = {"dgms", "cocycles", "num_edges", "dperm2all", "idx_perm", "r_cover"}


def _circle(n=24, noise=0.05, seed=0):
    rng = np.random.default_rng(seed)
    angles = np.linspace(0.0, 2.0 * math.pi, n, endpoint=False)
    points = np.column_stack([np.cos(angles), np.sin(angles)])
    return points + noise * rng.standard_normal(points.shape)


def _cloud(n=30, dim=3, seed=1):
    return np.random.default_rng(seed).random((n, dim))


def _distances(points):
    differences = points[:, None, :] - points[None, :, :]
    return np.sqrt((differences**2).sum(axis=-1))


def _upper(matrix):
    return matrix[np.triu_indices(len(matrix), k=1)]


def _bars(dgms):
    return [
        (dim, float(birth), float(death))
        for dim, dgm in enumerate(dgms)
        for birth, death in dgm
    ]


def _assert_shapes(result, maxdim):
    assert set(result) == KEYS
    assert len(result["dgms"]) == maxdim + 1
    for dgm in result["dgms"]:
        assert dgm.dtype == np.float64
        assert dgm.ndim == 2 and dgm.shape[1] == 2
    assert len(result["cocycles"]) == maxdim + 1
    assert isinstance(result["num_edges"], int)
    assert isinstance(result["r_cover"], float)


def _assert_points_diagrams(points, maxdim, coeff):
    result = holos_tda.ripser(points, maxdim=maxdim, coeff=coeff)
    _assert_shapes(result, maxdim)
    assert result["cocycles"] == [[] for _ in range(maxdim + 1)]
    assert _bars(result["dgms"]) == holos_tda.rips_points(
        points, max_dim=maxdim, modulus=coeff
    )
    return result


def _assert_full_points_result(result, n):
    assert result["dperm2all"].shape == (n, n)
    assert np.array_equal(result["idx_perm"], np.arange(n))
    assert result["r_cover"] == 0.0
    assert len(result["dgms"][0]) == n
    assert result["dgms"][0][-1][1] == math.inf


def test_points_result_shapes_and_diagrams():
    points = _circle()
    for maxdim in (0, 1, 2):
        for coeff in (2, 3):
            result = _assert_points_diagrams(points, maxdim, coeff)
    _assert_full_points_result(result, len(points))


def test_points_num_edges_use_enclosing_radius():
    points = _cloud()
    result = holos_tda.ripser(points)
    matrix = result["dperm2all"]
    radius = matrix.max(axis=1).min()
    assert np.allclose(matrix, _distances(points), rtol=1e-12, atol=0.0)
    assert result["num_edges"] == np.count_nonzero(_upper(matrix) <= radius)
    assert 0 < result["num_edges"] <= len(_upper(matrix))


@pytest.mark.parametrize("distance", [1e-200, 1e200])
def test_euclidean_distances_preserve_float64_range(distance):
    result = holos_tda.ripser([[0.0], [distance]], maxdim=0)
    assert result["dperm2all"].tolist() == [[0.0, distance], [distance, 0.0]]
    assert result["dgms"][0].tolist() == [[0.0, distance], [0.0, math.inf]]
    assert result["num_edges"] == 1


@pytest.mark.parametrize("scale", [1e-200, 1e200])
def test_greedy_distances_match_full_rows_at_extreme_scales(scale):
    points = np.array([[0.0, 0.0], [0.0, scale], [3 * scale, 4 * scale]])
    full = holos_tda.ripser(points)
    sample = holos_tda.ripser(points, n_perm=2)
    assert sample["idx_perm"].tolist() == [0, 2]
    assert sample["r_cover"] == scale
    np.testing.assert_array_equal(sample["dperm2all"], full["dperm2all"][[0, 2]])


def test_real_input_and_sampling_errors():
    points = np.array([[0.0], [1j]])
    for solve in (holos_tda.ripser, holos_tda.rips_cycles, holos_tda.rips_points):
        with pytest.raises(ValueError, match="real"):
            solve(points)
    for n_perm in (False, 0.0, []):
        with pytest.raises(ValueError, match="n_perm"):
            holos_tda.ripser(points.real, n_perm=n_perm)
    with pytest.raises(ValueError, match="NaN distance between vertices 0 and 1"):
        holos_tda.ripser([[0, math.nan], [math.nan, 0]], distance_matrix=True)


@pytest.mark.parametrize(
    "points",
    [
        np.ma.array([[0.0], [1.0]], mask=[[False], [True]]),
        [[0.0], np.ma.array([1.0], mask=True)],
    ],
)
def test_masked_coordinates_are_rejected(points):
    for solve in (holos_tda.ripser, holos_tda.rips_cycles, holos_tda.rips_points):
        with pytest.raises(ValueError, match="masked"):
            solve(points)


def test_condensed_requires_a_vector_for_one_distance():
    with pytest.raises(ValueError):
        holos_tda.rips_condensed(np.array(7.0))
    assert holos_tda.rips_condensed(np.array([7.0])) == holos_tda.rips_points([[0.0], [7.0]])


def test_masked_distances_are_rejected():
    matrix = np.ma.array([[0.0, 1.0], [1.0, 0.0]], mask=[[0, 1], [0, 0]])
    with pytest.raises(ValueError, match="masked"):
        holos_tda.ripser(matrix, distance_matrix=True)
    with pytest.raises(ValueError, match="masked"):
        holos_tda.rips_condensed(matrix[0, 1:])


@pytest.mark.parametrize("column", [0, 1, 2])
def test_masked_sparse_triplets_are_rejected(column):
    triplets = np.ma.array([[0, 1, 2]], mask=False)
    triplets[0, column] = np.ma.masked
    with pytest.raises(ValueError, match="masked"):
        holos_tda.rips_sparse(2, triplets)


def test_arrays_without_masked_entries_keep_their_values():
    expected = holos_tda.rips_points([[0.0], [2.0]])
    assert holos_tda.rips_points(np.ma.array([[0.0], [2.0]])) == expected
    assert holos_tda.rips_condensed(np.ma.array([2.0], mask=False)) == expected
    assert holos_tda.rips_sparse(2, np.ma.array([[0, 1, 2]], mask=False)) == expected


@pytest.mark.parametrize(
    "solve, args",
    [
        (holos_tda.rips_points, ([[0.0], [np.complex64(1 + 2j)]],)),
        (holos_tda.rips_condensed, (np.array([np.complex64(1 + 2j)], dtype=object),)),
        (holos_tda.rips_sparse, (2, [(0, 1, np.complex64(1 + 2j))])),
        (holos_tda.rips_cycles, (memoryview(np.array([[0j], [1j]])),)),
        (holos_tda.ripser, (memoryview(np.array([[0j], [1j]])),)),
    ],
)
def test_complex_scalars_are_rejected(solve, args):
    with pytest.raises(ValueError, match="real"):
        solve(*args)


@pytest.mark.parametrize("coordinate", [math.inf, math.nan, None])
def test_scipy_metric_checks_coordinates_before_sampling(coordinate):
    pytest.importorskip("scipy.spatial.distance")
    with pytest.raises(ValueError, match="finite"):
        holos_tda.ripser([[0.0], [coordinate]], metric="cityblock", n_perm=1)


def test_scipy_metric_requires_coordinates():
    pytest.importorskip("scipy.spatial.distance")
    with pytest.raises(ValueError, match="coordinate"):
        holos_tda.ripser([[], []], metric="cityblock")


def test_scipy_metric_rejects_undefined_distances_outside_sample():
    pytest.importorskip("scipy.spatial.distance")
    with pytest.raises(ValueError, match="NaN"):
        holos_tda.ripser([[1.0, 0.0], [0.0, 0.0]], metric="cosine", n_perm=1)


@pytest.mark.parametrize("n_perm, source", [(1, 0.0), (2, 2.0)])
@pytest.mark.parametrize("distance", [-1.0, -math.inf])
def test_scipy_metric_rejects_negative_distances_outside_sample(n_perm, source, distance):
    pytest.importorskip("scipy.spatial.distance")

    def metric(x, y):
        if {x[0], y[0]} == {source, 1.0}:
            return distance
        return abs(x[0] - y[0])

    with pytest.raises(ValueError, match="non-negative"):
        holos_tda.ripser([[0.0], [1.0], [2.0]], metric=metric, n_perm=n_perm)


def test_scipy_metric_keeps_infinite_distances_during_sampling():
    pytest.importorskip("scipy.spatial.distance")

    def metric(x, y):
        return 0.0 if x[0] == y[0] else math.inf

    result = holos_tda.ripser([[0.0], [1.0], [2.0]], metric=metric, n_perm=2)
    assert result["idx_perm"].tolist() == [0, 1]
    assert result["r_cover"] == math.inf
    assert result["num_edges"] == 0


def test_full_cosine_sample_has_zero_radius_and_can_be_reused():
    pytest.importorskip("scipy.spatial.distance")
    result = holos_tda.ripser([[1, 1], [1, -1]], metric="cosine", n_perm=2)
    assert result["r_cover"] == 0
    replay = holos_tda.ripser(result["dperm2all"], metric="precomputed")
    assert _bars(replay["dgms"]) == _bars(result["dgms"])


def test_sample_radius_uses_the_distances_to_selected_points_too():
    pytest.importorskip("scipy.spatial.distance")

    def metric(x, y):
        return 4.0 if x[0] == y[0] else abs(x[0] - y[0])

    result = holos_tda.ripser([[0.0], [1.0], [3.0]], metric=metric, n_perm=2)
    assert result["idx_perm"].tolist() == [0, 2]
    assert result["r_cover"] == 3.0

    full = holos_tda.ripser([[0.0], [1.0], [3.0]], metric=metric, n_perm=3)
    np.testing.assert_array_equal(full["dperm2all"][:, full["idx_perm"]].diagonal(), 4.0)
    assert full["num_edges"] == 2


def test_recursive_sequence_is_not_a_point_cloud():
    row = []
    row.append(row)
    with pytest.raises(ValueError):
        holos_tda.rips_points([row])


def test_finite_threshold_passes_through():
    points = _cloud()
    result = holos_tda.ripser(points, thresh=0.4)
    assert _bars(result["dgms"]) == holos_tda.rips_points(
        points, threshold=0.4
    )
    upper = _upper(result["dperm2all"])
    assert result["num_edges"] == np.count_nonzero(upper <= 0.4)


def test_dense_matrix_matches_condensed():
    points = _cloud()
    matrix = _distances(points)
    expected = holos_tda.rips_condensed(_upper(matrix), max_dim=1)
    for options in ({"distance_matrix": True}, {"metric": "precomputed"}):
        result = holos_tda.ripser(matrix, **options)
        _assert_shapes(result, 1)
        assert _bars(result["dgms"]) == expected
        assert np.array_equal(result["dperm2all"], matrix)
        radius = matrix.max(axis=1).min()
        assert result["num_edges"] == np.count_nonzero(_upper(matrix) <= radius)


def test_empty_dense_matrix_matches_empty_point_cloud():
    points = holos_tda.ripser(np.empty((0, 2)))
    precomputed = holos_tda.ripser(np.empty((0, 0)), distance_matrix=True)
    for result in (points, precomputed):
        _assert_shapes(result, 1)
        assert _bars(result["dgms"]) == []
        assert result["dperm2all"].shape == (0, 0)
        assert result["idx_perm"].shape == (0,)
        assert result["num_edges"] == 0


def test_infinite_dense_distances_do_not_count_as_edges():
    matrix = [[0.0, 1.0, math.inf], [1.0, 0.0, math.inf], [math.inf, math.inf, 0.0]]
    result = holos_tda.ripser(matrix, distance_matrix=True)
    assert result["num_edges"] == 1
    assert _bars(result["dgms"]) == holos_tda.rips_sparse(3, [(0, 1, 1.0)])


def test_points_and_dense_matrix_agree():
    points = _circle()
    from_points = holos_tda.ripser(points)["dgms"]
    from_matrix = holos_tda.ripser(_distances(points), distance_matrix=True)["dgms"]
    for left, right in zip(from_points, from_matrix):
        assert left.shape == right.shape
        assert np.allclose(left, right, rtol=1e-12, atol=0.0)


def test_precomputed_cutoff_preserves_repeated_loops_and_inactive_distances():
    matrix = np.full((96, 96), math.inf, order="F")
    np.fill_diagonal(matrix, 0.0)
    for start in (0, 4):
        for i in range(4):
            u, v = start + i, start + (i + 1) % 4
            matrix[u, v] = matrix[v, u] = 1.0
    matrix[8, 9] = matrix[9, 8] = -0.0
    matrix[10, 11] = matrix[11, 10] = np.nextafter(1.0, 2.0)
    matrix.flags.writeable = False
    options = dict(
        metric="precomputed", thresh=1, coeff=3, do_cycles=True, do_cocycles=True
    )
    expected = holos_tda.ripser(matrix[:8, :8], **options)
    result = holos_tda.ripser(matrix, **options)
    assert result["num_edges"] == 9
    assert len(result["dgms"][0]) == 95
    np.testing.assert_array_equal(result["dgms"][1], [[1, math.inf]] * 2)
    np.testing.assert_array_equal(result["dperm2all"], matrix)
    for key in ("cycles", "cocycles"):
        left, right = expected[key], result[key]
        if key == "cocycles":
            left, right = left[1], right[1]
        assert len(left) == len(right) == 2
        for x, y in zip(left, right):
            np.testing.assert_array_equal(x, y)


def test_precomputed_cutoff_keeps_vertex_labels_on_a_strided_view():
    matrix = np.full((526, 526), math.inf)[::2, ::-2]
    np.fill_diagonal(matrix, 0.0)
    vertices = [2, 127, 128, 255]
    for u, v in zip(vertices, vertices[1:] + vertices[:1]):
        matrix[u, v] = matrix[v, u] = 0.0
    result = holos_tda.ripser(
        matrix, distance_matrix=True, thresh=0, do_cycles=True, coeff=47
    )
    assert result["num_edges"] == 4
    np.testing.assert_array_equal(result["dgms"][1], [[0, math.inf]])
    assert set(result["cycles"][0][:, :2].flat) == set(vertices)


def test_square_reports_the_first_asymmetric_pair_in_row_order():
    matrix = np.zeros((768, 768), order="F")
    matrix[730, 400] = 2.0
    matrix[410, 411] = math.nan
    with pytest.raises(ValueError, match=r"not symmetric at \(400, 730\)"):
        holos_tda.ripser(matrix, metric="precomputed", thresh=0)


def test_precomputed_cutoff_reports_the_condensed_index_of_a_negative_weight():
    matrix = np.full((96, 96), math.inf)
    np.fill_diagonal(matrix, 0.0)
    matrix[1, 3] = matrix[3, 1] = -1
    with pytest.raises(ValueError, match=r"condensed index 96 for pair \(1, 3\)"):
        holos_tda.ripser(matrix, metric="precomputed", thresh=0)


@pytest.mark.parametrize("thresh", [math.inf, 1.25])
def test_returned_distances_reproduce_bars_cycles_and_cocycles(thresh):
    points = _circle(n=14)[::-1]
    options = dict(thresh=thresh, coeff=3, do_cocycles=True, do_cycles=True)
    result = holos_tda.ripser(points, metric="l2", n_perm=0, **options)
    matrix = result["dperm2all"]
    assert matrix.flags.writeable and matrix.flags.c_contiguous
    replay = holos_tda.ripser(matrix, metric="precomputed", **options)
    assert result["num_edges"] == replay["num_edges"]
    assert _bars(result["dgms"]) == _bars(replay["dgms"])
    for path in ("cocycles", "cycles"):
        a, b = result[path], replay[path]
        if path == "cocycles":
            a, b = a[1], b[1]
        assert len(a) == len(b) > 0
        for x, y in zip(a, b):
            np.testing.assert_array_equal(x, y)


def test_overflowing_point_distance_does_not_count_as_an_edge():
    v = sys.float_info.max
    result = holos_tda.ripser([[-v], [v]])
    assert result["num_edges"] == 0
    assert result["dperm2all"][0, 1] == math.inf
    assert _bars(result["dgms"]) == [(0, 0.0, math.inf)] * 2


def test_scipy_sparse_matrix():
    sparse = pytest.importorskip("scipy.sparse")
    triplets = [(0, 1, 1.0), (1, 2, 1.0), (2, 3, 1.0), (0, 3, 1.0), (0, 2, 2.0)]
    rows, cols, values = zip(*triplets)
    upper = sparse.coo_matrix((values, (rows, cols)), shape=(4, 4))
    expected = holos_tda.rips_sparse(4, triplets)
    for matrix in (
        upper, upper.T.tocsr(), (upper + upper.T).tocsr(), upper.todok(), upper.tolil()
    ):
        result = holos_tda.ripser(matrix, distance_matrix=True)
        _assert_shapes(result, 1)
        assert _bars(result["dgms"]) == expected
        assert result["dperm2all"] is matrix
        assert result["num_edges"] == 5
        assert np.array_equal(result["idx_perm"], np.arange(4))
    truncated = holos_tda.ripser(upper, distance_matrix=True, thresh=1.0)
    assert _bars(truncated["dgms"]) == holos_tda.rips_sparse(
        4, triplets, threshold=1.0
    )
    assert truncated["num_edges"] == 4


@pytest.mark.parametrize(
    ("rows", "cols", "options"),
    [
        ([0], [1], {"metric": "precomputed"}),
        ([0, 1], [1, 0], {"distance_matrix": True}),
    ],
)
def test_sparse_positive_infinity_is_an_absent_edge(rows, cols, options):
    sparse = pytest.importorskip("scipy.sparse")
    matrix = sparse.coo_matrix(
        ([math.inf] * len(rows), (rows, cols)), shape=(2, 2)
    )
    result = holos_tda.ripser(matrix, **options)
    assert result["num_edges"] == 0
    assert _bars(result["dgms"]) == holos_tda.rips_sparse(2, [])


def test_sparse_positive_infinity_still_checks_triangle_conflicts():
    sparse = pytest.importorskip("scipy.sparse")
    matrix = sparse.coo_matrix(
        ([1.0, math.inf], ([0, 1], [1, 0])), shape=(2, 2)
    )
    with pytest.raises(ValueError, match="differ"):
        holos_tda.ripser(matrix, distance_matrix=True)


@pytest.mark.parametrize("weight", [math.nan, -math.inf])
def test_sparse_nan_and_negative_infinity_are_rejected(weight):
    sparse = pytest.importorskip("scipy.sparse")
    matrix = sparse.coo_matrix(([weight], ([0], [1])), shape=(2, 2))
    with pytest.raises(ValueError):
        holos_tda.ripser(matrix, distance_matrix=True)


def test_masked_scipy_sparse_weight_is_rejected():
    sparse = pytest.importorskip("scipy.sparse")
    matrix = sparse.csr_matrix(([1.0], ([0], [1])), shape=(2, 2))
    matrix.data = np.ma.array(matrix.data, mask=True)
    with pytest.raises(ValueError, match="masked"):
        holos_tda.ripser(matrix, distance_matrix=True)


def test_edge_count_and_diagram_use_the_same_sparse_snapshot(monkeypatch):
    sparse = pytest.importorskip("scipy.sparse")
    x = sparse.coo_matrix(([1.0], ([0], [1])), shape=(2, 2))
    pack = ripser_compat._pack_triplet_columns

    def pack_then_change_weight(*columns):
        packed = pack(*columns)
        x.data[0] = 2.0
        return packed

    monkeypatch.setattr(ripser_compat, "_pack_triplet_columns", pack_then_change_weight)
    result = holos_tda.ripser(x, metric="precomputed", thresh=1.0)
    assert _bars(result["dgms"]) == [(0, 0.0, 1.0), (0, 0.0, math.inf)]
    assert result["num_edges"] == 1
    assert result["dperm2all"] is x


def test_coo_duplicates_after_an_in_place_coordinate_edit():
    sparse = pytest.importorskip("scipy.sparse")
    x = sparse.coo_matrix(([1.0, 1.0], ([0, 0], [1, 2])), shape=(3, 3))
    x.sum_duplicates()
    x.col[1] = 1
    result = holos_tda.ripser(x, metric="precomputed", thresh=1.0)
    assert _bars(result["dgms"]) == [(0, 0.0, math.inf)] * 3
    assert result["num_edges"] == 0
    assert x.data.tolist() == [1.0, 1.0]


def test_coo_duplicates_sum_before_symmetry_checks_and_leave_input_unchanged():
    sparse = pytest.importorskip("scipy.sparse")
    rows = [2, 1, 0, 0, 3, 0, 0, 1, 3]
    cols = [1, 0, 1, 3, 2, 1, 2, 1, 0]
    values = [1, 1, 0.25, 0, 1, 0.75, 2, 0, 0]
    x = sparse.coo_matrix((values, (rows, cols)), shape=(5, 5))
    result = holos_tda.ripser(x, metric="precomputed", thresh=1.0)
    expected = [(0, 1, 1), (1, 2, 1), (2, 3, 1), (0, 3, 0)]
    assert _bars(result["dgms"]) == holos_tda.rips_sparse(5, expected)
    assert result["num_edges"] == 4
    assert result["dperm2all"] is x
    assert x.row.tolist() == rows
    assert x.col.tolist() == cols
    assert x.data.tolist() == values
    x.data[2] = 0.5
    with pytest.raises(ValueError, match="differ"):
        holos_tda.ripser(x, metric="precomputed", thresh=0.0)


def test_precomputed_sparse_zeros_are_edges_only_off_the_diagonal():
    sparse = pytest.importorskip("scipy.sparse")
    x = sparse.coo_matrix(([0, 0, 0], ([0, 1, 2], [0, 0, 1])), shape=(4, 4))
    result = holos_tda.ripser(x, metric="precomputed", thresh=0.0)
    assert result["num_edges"] == 2
    assert _bars(result["dgms"]) == [(0, 0.0, math.inf)] * 2


def test_full_sparse_matrix_matches_dense():
    sparse = pytest.importorskip("scipy.sparse")
    matrix = _distances(_cloud(n=12))
    dense = holos_tda.ripser(matrix, distance_matrix=True)
    full = holos_tda.ripser(sparse.csr_matrix(matrix), distance_matrix=True)
    assert _bars(full["dgms"]) == _bars(dense["dgms"])


def test_scipy_metric_matches_pdist():
    distance = pytest.importorskip("scipy.spatial.distance")
    points = _cloud()
    condensed = distance.pdist(points, metric="cityblock")
    expected = holos_tda.rips_condensed(condensed, max_dim=1)
    for metric in ("cityblock", "manhattan", "l1"):
        result = holos_tda.ripser(points, metric=metric)
        assert _bars(result["dgms"]) == expected
        assert np.array_equal(_upper(result["dperm2all"]), condensed)


@pytest.mark.parametrize(
    "metric",
    [
        "seuclidean", "SE", "s", "test_seuclidean",
        "mahalanobis", "Mahal", "mah", "test_mahalanobis",
    ],
)
def test_sampled_metric_keeps_the_edge_below_the_cutoff(metric):
    distance = pytest.importorskip("scipy.spatial.distance")
    points = [[0.0], [1.0], [3.0]]
    full = distance.squareform(distance.pdist(points, metric=metric))
    result = holos_tda.ripser(points, metric=metric, n_perm=2, thresh=2.0)
    assert result["idx_perm"].tolist() == [0, 2]
    np.testing.assert_allclose(result["dperm2all"], full[[0, 2]], rtol=1e-14)
    assert result["num_edges"] == 1
    np.testing.assert_allclose(
        result["dgms"][0], [[0.0, full[0, 2]], [0.0, math.inf]], rtol=1e-14
    )


@pytest.mark.parametrize("metric", ["seuclidean", "mahalanobis"])
def test_sampled_metric_matches_precomputed_distances(metric):
    distance = pytest.importorskip("scipy.spatial.distance")
    points = _cloud(n=23, dim=4)[:, ::2]
    full = distance.squareform(distance.pdist(points, metric=metric))
    expected = holos_tda.ripser(full, distance_matrix=True, n_perm=7)
    result = holos_tda.ripser(points, metric=metric, n_perm=7)
    np.testing.assert_array_equal(result["idx_perm"], expected["idx_perm"])
    np.testing.assert_allclose(result["dperm2all"], expected["dperm2all"], rtol=1e-14)
    assert math.isclose(result["r_cover"], expected["r_cover"], rel_tol=1e-14)
    for actual, reference in zip(result["dgms"], expected["dgms"]):
        np.testing.assert_allclose(actual, reference, rtol=1e-14)


@pytest.mark.parametrize(
    "points, metric, message",
    [
        ([[0.0]], "seuclidean", "at least two points"),
        ([[0.0, 0.0], [0.0, 1.0]], "se", "NaN"),
        ([[0.0, 0.0], [1.0, 1.0]], "mah", "more points than dimensions"),
    ],
)
def test_sampled_metric_rejects_undefined_estimates(points, metric, message):
    pytest.importorskip("scipy.spatial.distance")
    with pytest.raises(ValueError, match=message):
        holos_tda.ripser(points, metric=metric, n_perm=1)


def _near(left, right, tol):
    return math.isclose(left, right, rel_tol=tol, abs_tol=tol)


def _assert_same_multiset(ours, theirs, tol=1e-6):
    remaining = [tuple(bar) for bar in np.asarray(theirs, dtype=np.float64)]
    for birth, death in ours:
        match = next(
            (
                k
                for k, (other_birth, other_death) in enumerate(remaining)
                if _near(birth, other_birth, tol) and _near(death, other_death, tol)
            ),
            None,
        )
        assert match is not None, (birth, death, remaining)
        remaining.pop(match)
    assert not remaining, remaining


def test_diagrams_match_ripser_py():
    ripser_py = pytest.importorskip("ripser")
    for points in (_circle(), _circle(n=40, noise=0.2, seed=2), _cloud()):
        for coeff in (2, 3):
            ours = holos_tda.ripser(points, maxdim=1, coeff=coeff)
            theirs = ripser_py.ripser(points, maxdim=1, coeff=coeff)
            for dim in (0, 1):
                _assert_same_multiset(ours["dgms"][dim], theirs["dgms"][dim])


def _class_scales(matrix, coeff):
    _, classes = holos_tda.rips_condensed_classes(
        _upper(matrix), max_dim=1, modulus=coeff
    )
    return {
        (record["birth"], math.inf if record["death"] is None else record["death"]):
        record["scale"]
        for record in classes
    }


def _holos_terms(rows, matrix, scale, coeff):
    terms = {}
    for i, j, value in rows.tolist():
        assert i > j
        assert 0 <= value < coeff
        assert matrix[i, j] <= scale
        terms[(j, i)] = (coeff - value) % coeff
    return terms


def _assert_closed(terms, matrix, scale, coeff):
    for a, b, c in itertools.combinations(range(len(matrix)), 3):
        if max(matrix[a, b], matrix[a, c], matrix[b, c]) > scale:
            continue
        total = terms.get((b, c), 0) - terms.get((a, c), 0) + terms.get((a, b), 0)
        assert total % coeff == 0, (a, b, c)


def _assert_cocycle(rows, birth, death, scale, matrix, coeff):
    assert rows.dtype == np.int64 and rows.shape[1] == 3 and len(rows) > 0
    if death != math.inf:
        assert scale == np.nextafter(death, 0.0)
    assert birth <= scale
    terms = _holos_terms(rows, matrix, scale, coeff)
    _assert_closed(terms, matrix, scale, coeff)


def _assert_cocycles_for_coefficient(matrix, coeff):
    result = holos_tda.ripser(
        matrix, distance_matrix=True, coeff=coeff, do_cocycles=True
    )
    _assert_shapes(result, 1)
    assert result["cocycles"][0] == []
    dgm, cocycles = result["dgms"][1], result["cocycles"][1]
    assert len(dgm) > 0 and len(cocycles) == len(dgm)
    scales = _class_scales(matrix, coeff)
    for (birth, death), rows in zip(dgm, cocycles):
        scale = scales[(birth, death)]
        _assert_cocycle(rows, birth, death, scale, matrix, coeff)


def test_cocycles_align_with_h1_bars():
    matrix = _distances(_circle(n=20, noise=0.1, seed=3))
    for coeff in (2, 3, 47):
        _assert_cocycles_for_coefficient(matrix, coeff)


def test_ripser_orientation_preserves_the_checked_class_over_an_odd_prime():
    points = [[0, 0], [4, 0], [4, 3], [0, 3.5]]
    result = holos_tda.ripser(points, coeff=47, do_cocycles=True)
    rows = result["cocycles"][1][0].tolist()
    artifact = holos_tda.persistent_class_points(points, modulus=47)["artifact"]
    proof = holos_tda.verify_persistent_class(artifact, points=points)
    assert sorted(map(tuple, rows)) == sorted(
        (v, u, -k % 47) for u, v, k in proof.cocycle
    )
    factor = proof.restricted_cochain_factor
    assert factor(rows, scale=proof.scale, modulus=47) == 1
    negated = [(i, j, -value) for i, j, value in rows]
    assert factor(negated, scale=proof.scale, modulus=47) == 46


def test_cocycles_feed_circular_coordinates():
    matrix = _distances(_circle(n=20, noise=0.02, seed=4))
    result = holos_tda.ripser(matrix, distance_matrix=True, coeff=47, do_cocycles=True)
    dgm = result["dgms"][1]
    longest = int(np.argmax(dgm[:, 1] - dgm[:, 0]))
    coordinate = holos_tda.circular_coordinates(
        matrix,
        result["cocycles"][1][longest].tolist(),
        float(np.nextafter(dgm[longest, 1], 0.0)),
        modulus=47,
    )
    assert len(coordinate["coordinate"]["phase"]) == len(matrix)


def test_cocycles_from_points_and_sparse_input():
    points = _circle(n=16, seed=5)
    result = holos_tda.ripser(points, coeff=3, do_cocycles=True)
    assert len(result["cocycles"][1]) == len(result["dgms"][1])
    assert holos_tda.ripser(points, maxdim=0, do_cocycles=True)["cocycles"] == [[]]
    sparse = pytest.importorskip("scipy.sparse")
    triplets = [(0, 1, 1.0), (1, 2, 1.0), (2, 3, 1.0), (0, 3, 1.0)]
    rows, cols, values = zip(*triplets)
    matrix = sparse.coo_matrix((values, (rows, cols)), shape=(4, 4))
    cycle = holos_tda.ripser(matrix, distance_matrix=True, do_cocycles=True)
    (cocycle,) = cycle["cocycles"][1]
    assert cycle["dgms"][1].tolist() == [[1.0, math.inf]]
    assert len(cocycle) > 0 and all(i > j for i, j, _ in cocycle.tolist())


def _assert_greedy_permutation(result):
    idx_perm, dperm2all = result["idx_perm"], result["dperm2all"]
    assert len(idx_perm) == 10 and idx_perm[0] == 0
    assert len(set(idx_perm.tolist())) == 10
    assert dperm2all.shape == (10, 40)
    for k in range(1, 10):
        nearest = dperm2all[:k].min(axis=0)
        assert idx_perm[k] == np.argmax(nearest)
    assert result["r_cover"] > 0.0
    assert result["r_cover"] == dperm2all.min(axis=0).max()


def _assert_subsample_is_deterministic(points, result):
    again = holos_tda.ripser(points, n_perm=10)
    assert np.array_equal(again["idx_perm"], result["idx_perm"])
    assert again["r_cover"] == result["r_cover"]
    assert _bars(again["dgms"]) == _bars(result["dgms"])
    from_matrix = holos_tda.ripser(_distances(points), distance_matrix=True, n_perm=10)
    assert np.array_equal(from_matrix["idx_perm"], result["idx_perm"])


def test_greedy_subsample():
    points = _cloud(n=40)
    result = holos_tda.ripser(points, n_perm=10)
    _assert_greedy_permutation(result)
    assert _bars(result["dgms"]) == holos_tda.rips_points(
        points[result["idx_perm"]], max_dim=1
    )
    _assert_subsample_is_deterministic(points, result)
    assert holos_tda.ripser(points, n_perm=40)["r_cover"] == 0.0


@pytest.mark.parametrize(
    "coordinates, indices",
    [
        ([0.0, 0.0, 0.0], [0, 1, 2]),
        ([0.0, 0.0, 2.0, -2.0, 2.0], [0, 2, 3, 1]),
    ],
)
def test_greedy_ties_use_lowest_unselected_index(coordinates, indices):
    points = np.array(coordinates)[:, None]
    matrix = _distances(points)
    for data, precomputed in ((points, False), (matrix, True)):
        result = holos_tda.ripser(data, distance_matrix=precomputed, n_perm=len(indices))
        np.testing.assert_array_equal(result["idx_perm"], indices)
        np.testing.assert_array_equal(result["dperm2all"], matrix[indices])
        assert result["r_cover"] == 0.0


def test_non_contiguous_float32_and_nested_list_inputs():
    nested = [
        [0.0, 0.0],
        [1.0, 0.0],
        [1.0, 1.0],
        [0.0, 1.0],
        [0.5, 1.5],
        [1.5, 0.5],
    ]
    base = np.array(nested, dtype=np.float64)
    transposed = base.T.copy().T
    padded = np.zeros((len(nested) * 2, 4), dtype=np.float64)
    padded[::2, ::2] = base
    strided = padded[::2, ::2]
    f32 = np.array(nested, dtype=np.float32)
    assert not transposed.flags["C_CONTIGUOUS"]
    assert not strided.flags["C_CONTIGUOUS"]
    expected = holos_tda.rips_points(nested, max_dim=1)
    for points in (base, transposed, strided, f32, nested):
        assert holos_tda.rips_points(points, max_dim=1) == expected
        assert _bars(holos_tda.ripser(points, maxdim=1)["dgms"]) == expected
    condensed = _upper(_distances(base))
    condensed_strided = np.repeat(condensed, 2)[::2]
    assert not condensed_strided.flags["C_CONTIGUOUS"]
    expected_condensed = holos_tda.rips_condensed(condensed.tolist(), max_dim=1)
    assert holos_tda.rips_condensed(condensed_strided, max_dim=1) == expected_condensed
    matrix = _distances(_circle(n=16, noise=0.02, seed=6))
    result = holos_tda.ripser(matrix, distance_matrix=True, coeff=47, do_cocycles=True)
    cocycle = result["cocycles"][1][0].tolist()
    scale = float(np.nextafter(result["dgms"][1][0, 1], 0.0))
    padded_matrix = np.zeros((len(matrix) * 2, len(matrix) * 2), dtype=np.float64)
    padded_matrix[::2, ::2] = matrix
    strided_matrix = padded_matrix[::2, ::2]
    assert not strided_matrix.flags["C_CONTIGUOUS"]
    expected_phase = holos_tda.circular_coordinates(
        matrix.tolist(), cocycle, scale, modulus=47
    )["coordinate"]["phase"]
    assert (
        holos_tda.circular_coordinates(strided_matrix, cocycle, scale, modulus=47)[
            "coordinate"
        ]["phase"]
        == expected_phase
    )


def test_n_jobs_argument():
    points = _circle(n=20, seed=7)
    serial = _bars(holos_tda.ripser(points, maxdim=1, n_jobs=1)["dgms"])
    assert _bars(holos_tda.ripser(points, maxdim=1, n_jobs=2)["dgms"]) == serial
    assert _bars(holos_tda.ripser(points, maxdim=1, n_jobs=-1)["dgms"]) == serial
    assert _bars(holos_tda.ripser(points, n_jobs=np.int64(1))["dgms"]) == serial
    for invalid in (0, -2, True, np.bool_(True), np.float64(1), np.timedelta64(1, "ns")):
        with pytest.raises(ValueError, match="n_jobs"):
            holos_tda.ripser(points, n_jobs=invalid)
        with pytest.raises(ValueError, match="n_jobs"):
            holos_tda.rips_points(points, n_jobs=invalid)
        with pytest.raises(ValueError, match="n_jobs"):
            holos_tda.rips_cycles(points, n_jobs=invalid)


@pytest.mark.parametrize("thresh", [True, "1", np.complex64(1j), np.timedelta64(1, "s")])
def test_cutoff_requires_a_real_scalar(thresh):
    with pytest.raises(ValueError, match="thresh"):
        holos_tda.ripser([[0.0]], thresh=thresh)


def test_invalid_arguments():
    points = _cloud(n=8)
    with pytest.raises(ValueError, match="H1 cocycles only"):
        holos_tda.ripser(points, maxdim=2, do_cocycles=True)
    for coeff in (0, 1, 4, 32771, 2.0, True):
        with pytest.raises(ValueError, match="prime"):
            holos_tda.ripser(points, coeff=coeff)
    for maxdim in (-1, sys.maxsize):
        with pytest.raises(ValueError, match="maxdim"):
            holos_tda.ripser(points, maxdim=maxdim)
    for n_perm in (-1, 9):
        with pytest.raises(ValueError, match="n_perm"):
            holos_tda.ripser(points, n_perm=n_perm)
    with pytest.raises(ValueError, match="two-dimensional"):
        holos_tda.ripser(points[0])


def test_invalid_dense_matrices():
    matrix = _distances(_cloud(n=6))
    asymmetric = matrix.copy()
    asymmetric[0, 1] += 0.5
    with pytest.raises(ValueError, match="symmetric"):
        holos_tda.ripser(asymmetric, distance_matrix=True)
    births = matrix.copy()
    births[2, 2] = 0.1
    with pytest.raises(ValueError, match="vertex births"):
        holos_tda.ripser(births, distance_matrix=True)
    with pytest.raises(ValueError, match="square"):
        holos_tda.ripser(matrix[:, :5], distance_matrix=True)


def test_invalid_sparse_matrices():
    sparse = pytest.importorskip("scipy.sparse")
    births = sparse.coo_matrix(([1.0, 0.5], ([0, 1], [1, 1])), shape=(2, 2))
    with pytest.raises(ValueError, match="vertex births"):
        holos_tda.ripser(births, distance_matrix=True)
    conflict = sparse.coo_matrix(([1.0, 2.0], ([0, 1], [1, 0])), shape=(2, 2))
    with pytest.raises(ValueError, match="differ"):
        holos_tda.ripser(conflict, distance_matrix=True)
    cycle = sparse.coo_matrix(([1.0], ([0], [1])), shape=(2, 2))
    with pytest.raises(ValueError, match="n_perm"):
        holos_tda.ripser(cycle, distance_matrix=True, n_perm=1)


def test_missing_dependencies(monkeypatch):
    points = _cloud(n=6)
    monkeypatch.setitem(sys.modules, "scipy.spatial.distance", None)
    with pytest.raises(ImportError, match="scipy"):
        holos_tda.ripser(points, metric="cityblock")
    monkeypatch.setattr(ripser_compat, "np", None)
    with pytest.raises(ImportError, match="numpy"):
        holos_tda.ripser(points)


def test_subsampling_rejects_negative_distances_outside_the_selected_square():
    distances = [[0.0, 1.0, 2.0], [1.0, 0.0, -1.0], [2.0, -1.0, 0.0]]
    with pytest.raises(ValueError, match="non-negative"):
        holos_tda.ripser(distances, distance_matrix=True, n_perm=1)
