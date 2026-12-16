"""Tests for ``holos_tda.rips_cycles`` and ``ripser(..., do_cycles=True)``.

Run with pytest. The module is skipped without numpy.
"""

import math

import pytest

import holos_tda

np = pytest.importorskip("numpy")

SQUARE = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]]


def _boundary(cycle, n, modulus):
    total = np.zeros(n, dtype=np.int64)
    for u, v, c in cycle:
        total[v] += c
        total[u] -= c
    return total % modulus


def assert_single_h1_bar(diagram, cycles):
    h1 = [bar for bar in diagram if bar[0] == 1]
    assert len(h1) == 1 and len(cycles) == 1
    assert h1[0][1] == 1.0 and math.isclose(h1[0][2], math.sqrt(2.0))


def assert_cycle_properties(cycle, n, modulus):
    assert cycle.dtype == np.int64 and cycle.shape[1] == 3
    assert not _boundary(cycle, n, modulus).any()
    assert all(u < v and 1 <= c < modulus for u, v, c in cycle)
    births = [tuple(row[:2]) for row in cycle if row[2] == 1]
    assert (0, 1) in births


@pytest.mark.parametrize("modulus", [2, 3, 5])
def test_square_cycle_is_closed_and_born_at_the_last_side(modulus):
    diagram, cycles = holos_tda.rips_cycles(SQUARE, modulus=modulus)
    assert_single_h1_bar(diagram, cycles)
    assert_cycle_properties(cycles[0], len(SQUARE), modulus)


def test_distance_matrix_input_matches_points():
    points = np.array(SQUARE)
    matrix = np.sqrt(((points[:, None] - points[None]) ** 2).sum(axis=2))
    strided = np.empty((8, 8), dtype=np.float64)[::2, ::2]
    strided[:] = matrix
    from_points = holos_tda.rips_cycles(points)
    for distances in (matrix, strided):
        from_matrix = holos_tda.rips_cycles(distances, distance_matrix=True)
        assert from_points[0] == from_matrix[0]
        assert len(from_points[1]) == len(from_matrix[1])


def test_sparse_triplets_match_points_without_scipy():
    diagonal = math.sqrt(2.0)
    triplets = [
        (0, 1, 1.0),
        (0, 2, diagonal),
        (0, 3, 1.0),
        (1, 2, 1.0),
        (1, 3, diagonal),
        (2, 3, 1.0),
    ]
    dense_diagram, dense_cycles = holos_tda.rips_cycles(SQUARE)
    sparse_diagram, sparse_cycles = holos_tda.rips_cycles_sparse(4, triplets)
    assert sparse_diagram == dense_diagram
    assert len(sparse_cycles) == len(dense_cycles)
    for sparse, dense in zip(sparse_cycles, dense_cycles):
        np.testing.assert_array_equal(sparse, dense)
    assert_cycle_properties(sparse_cycles[0], 4, 2)


@pytest.mark.parametrize(
    ("n", "triplets", "options", "message"),
    [
        (4, [], {"max_dim": 0}, "at least 1"),
        (4, [], {"modulus": 4}, "prime"),
        (4, [], {"n_jobs": 0}, "n_jobs"),
        (-1, [], {}, "nonnegative"),
        (4, [(0.5, 1, 1.0)], {}, "integer"),
    ],
)
def test_sparse_cycles_reject_invalid_arguments(n, triplets, options, message):
    with pytest.raises(ValueError, match=message):
        holos_tda.rips_cycles_sparse(n, triplets, **options)


def test_empty_square_has_no_vertices_but_empty_condensed_has_one():
    square_diagram, square_cycles = holos_tda.rips_cycles(
        np.empty((0, 0)), distance_matrix=True
    )
    assert square_diagram == [] and square_cycles == []
    assert holos_tda.rips_cycles_sparse(0, []) == ([], [])

    condensed_diagram = holos_tda.rips_condensed([])
    assert len(condensed_diagram) == 1
    assert condensed_diagram[0][0] == 0 and math.isinf(condensed_diagram[0][2])


@pytest.mark.parametrize(
    ("matrix", "message"),
    [
        ([[0.0, 1.0], [2.0, 0.0]], "symmetric"),
        ([[1.0, 1.0], [1.0, 0.0]], "diagonal"),
    ],
)
def test_distance_matrix_rejects_invalid_entries(matrix, message):
    with pytest.raises(ValueError, match=message):
        holos_tda.rips_cycles(matrix, distance_matrix=True)


def test_ripser_cycles_follow_the_h1_diagram():
    result = holos_tda.ripser(np.array(SQUARE), maxdim=1, do_cycles=True)
    assert len(result["cycles"]) == len(result["dgms"][1])
    assert "cycles" not in holos_tda.ripser(np.array(SQUARE), maxdim=1)
    with pytest.raises(ValueError):
        holos_tda.ripser(np.array(SQUARE), maxdim=0, do_cycles=True)


@pytest.mark.parametrize("coeff", [2, 3, 47])
@pytest.mark.parametrize("kind", ["points", "threshold", "distances", "sparse"])
def test_joint_witnesses_match_separate_results(coeff, kind):
    data = np.array(SQUARE)
    options = {"coeff": coeff, "n_jobs": 2}
    if kind == "threshold":
        options["thresh"] = 1.0
    if kind in ("distances", "sparse"):
        data = np.linalg.norm(data[:, None] - data[None, :], axis=-1)
        options["distance_matrix"] = True
        if kind == "sparse":
            data = pytest.importorskip("scipy.sparse").csr_matrix(data)
    both = holos_tda.ripser(data, do_cocycles=True, do_cycles=True, **options)
    assert len(both["dgms"][1]) == 1
    for key in ("cycles", "cocycles"):
        single = holos_tda.ripser(data, **{f"do_{key}": True}, **options)
        for dimension in (0, 1):
            np.testing.assert_array_equal(both["dgms"][dimension], single["dgms"][dimension])
        left, right = both[key], single[key]
        if key == "cocycles":
            left, right = left[1], right[1]
        assert len(left) == len(right) == 1
        np.testing.assert_array_equal(left[0], right[0])
