"""Tests for right derivatives of intervals in weighted flag filtrations."""

from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import combinations
from math import copysign, inf, nan, sqrt
from random import Random
from sys import float_info

import numpy as np
import pytest

from holos_tda import (
    DirectionalBar,
    rips_condensed,
    rips_directional_points,
    rips_directional_sparse,
    rips_sparse,
)
from rips_oracle import oracle


def _motions(rng, n, threshold):
    for u, v in combinations(range(n), 2):
        if rng.random() < 0.25:
            continue
        w = rng.randrange(5)
        lo = 0 if w == 0 else -2
        hi = 0 if w == threshold else 2
        yield u, v, w, rng.randint(lo, hi)


@pytest.mark.parametrize("modulus", [2, 3, 17])
def test_matches_independent_boundary_matrix(modulus):
    rng = Random(95421)
    for i in range(100):
        n = rng.randrange(9)
        threshold = rng.choice([None, 0, 2, 3.5])
        edges = list(_motions(rng, n, threshold))
        rng.shuffle(edges)
        triplets = [edge[:3] for edge in edges]
        rates = [edge[3] for edge in edges]
        options = dict(modulus=modulus, threshold=threshold, max_dim=i % 3)
        expected = oracle(n, edges, **options)
        actual = rips_directional_sparse(n, triplets, rates, **options)
        assert actual == [(*b[:5], int(b.birth == b.death)) for b in expected]
        at_zero = sorted(row[:3] for row in actual if row.birth < row.death)
        assert at_zero == rips_sparse(n, triplets, **options)


def test_motion_can_open_a_loop_without_a_positive_lifetime_at_zero():
    graph = np.array([[0, 1, 1], [1, 2, 1], [2, 3, 1], [3, 0, 1], [0, 2, 1]])
    rates = np.array([0, 0, 0, 1, 3], dtype=">f8")
    rows = rips_directional_sparse(4, graph[::-1], rates[::-1], n_jobs=2)
    assert rows[-1] == DirectionalBar(1, 1.0, 1.0, 1.0, 3.0, 1)
    assert rows[-1].death_velocity - rows[-1].birth_velocity == 2.0
    reverse = rips_directional_sparse(4, iter(graph), iter(-rates))
    assert not any(row.dim == 1 for row in reverse)


def test_velocity_at_infinite_death_is_absent():
    rows = rips_directional_sparse(3, [(0, 1, 0.0)], [1.0], max_dim=0)
    assert rows == [(0, 0.0, 0.0, 0.0, 1.0, 1)] + [(0, 0.0, inf, 0.0, None, 0)] * 2


def _reused_cell(values):
    cell = np.empty(())
    for value in values:
        cell[()] = value
        yield cell


def test_condensed_distances_copy_a_reused_cell():
    values = [1., 2., 3.]
    assert rips_condensed(_reused_cell(values)) == rips_condensed(values)


def test_sparse_velocities_copy_a_reused_cell():
    edges = [(0, 1, 1.), (1, 2, 2.)]
    rates = [1., -2.]
    actual = rips_directional_sparse(3, edges, _reused_cell(rates))
    assert actual == rips_directional_sparse(3, edges, rates)


def test_sparse_velocities_reject_a_mask_before_the_iterator_clears_it():
    def rates():
        cell = np.ma.array(1., mask=True)
        yield cell
        cell.mask = False
        yield cell

    with pytest.raises(ValueError, match="masked"):
        rips_directional_sparse(3, [(0, 1, 1.), (1, 2, 2.)], rates())


def test_sparse_weight_is_read_before_the_row_iterator_finishes():
    def row():
        yield 0
        yield 1
        cell = np.array(1.)
        yield cell
        cell[()] = 2.

    assert rips_sparse(2, [row()]) == rips_sparse(2, [(0, 1, 1.)])


def test_iterators_reject_nested_object_cells_like_lists():
    cell = np.array(3, dtype=object)
    for row in ([0, 1, cell], iter([0, 1, cell])):
        with pytest.raises(ValueError, match="scalars"):
            rips_sparse(2, [row])
    for points in ([[cell]], iter([[cell]])):
        with pytest.raises(ValueError, match="scalars"):
            rips_directional_points(points, [[0.]])


def test_sparse_row_checks_each_field_before_the_iterator_resumes():
    def row():
        cell = np.ma.array(0., mask=True)
        yield cell
        cell.mask = False
        yield 1
        yield 1.

    with pytest.raises(ValueError, match="masked"):
        rips_sparse(2, [row()])
    with pytest.raises(ValueError, match="scalars"):
        rips_sparse(2, [(0, 1, np.array([1.]))])


@pytest.mark.parametrize(
    "edges, rates, error",
    [
        ([(0, 1, 1)], [], "one velocity"),
        ([(0, 1, 1)], "7", "one-dimensional"),
        ([(0, 1, 1)], b"7", "one-dimensional"),
        ([(0, 1, 1)], np.array(7), "one-dimensional"),
        ([(0, 1, 1)], [[1]], "one-dimensional"),
        ([(0, 1, 1)], iter([np.array([1])]), "one-dimensional"),
        ([(0, 1, 1)], iter([np.array(2j)]), "real"),
        ([(0, 1, 1)], np.ma.masked_array([1], mask=True), "masked"),
        ([(0, 1, 1)], np.array([2j]), "real"),
        ([(0, 1, 1)], [nan], "finite velocity"),
        ([(0, 1, 2)], [inf], "finite velocity"),
        ([(0, 1, 0)], [-1], "negative velocity"),
        ([(0, 1, 1)], [1], "at threshold"),
        ([(0, 1, 1), (1, 0, 1)], [0, 0], "duplicate"),
    ],
)
def test_invalid_or_discontinuous_motion(edges, rates, error):
    with pytest.raises(ValueError, match=error):
        rips_directional_sparse(2, edges, rates, threshold=1.0)


@pytest.mark.parametrize("n", [True, -1, 3.5])
def test_requires_a_vertex_count(n):
    with pytest.raises(ValueError):
        rips_directional_sparse(n, [], [])


TETRA = [(1, 1, 1), (1, -1, -1), (-1, -1, 1), (-1, 1, -1)]
SQUARE = [(0, 0), (1, 0), (1, 1), (0, 1)]


def _loops(x, v, **kwargs):
    return [r for r in rips_directional_points(x, v, **kwargs) if r.dim == 1]


def test_one_direction_opens_a_loop():
    v = [(0, 0, -z) for _, _, z in TETRA]
    assert _loops(TETRA, v) == [
        DirectionalBar(1, sqrt(8), sqrt(8), -sqrt(2), 0, 1)
    ]
    assert not _loops(TETRA, [(0, 0, z) for _, _, z in TETRA])


def test_same_displayed_endpoints_can_have_distinct_opening_orders():
    x = [p + (0, 0) for p in TETRA]
    v = [(0, 0, 0) + p for p in SQUARE]
    assert _loops(x, v) == [DirectionalBar(1, sqrt(8), sqrt(8), 0, 0, 2)]

    tiny = 2.0**-32
    shifted = [p + (a * tiny, b * tiny) for p, (a, b) in zip(TETRA, SQUARE)]
    stationary = [(0,) * 5] * 4
    assert _loops(shifted, stationary) == [
        DirectionalBar(1, sqrt(8), sqrt(8), 0, 0, 0)
    ]


def test_coincident_points_separate_linearly():
    assert rips_directional_points([(2, 2)] * 2, [(0, 0), (3, 4)], max_dim=0) == [
        DirectionalBar(0, 0, 0, 0, 5, 1),
        DirectionalBar(0, 0, inf, 0, None, 0),
    ]


def test_octahedral_surface_under_dilation():
    x = [(s, 0, 0) for s in (-1, 1)] + [(0, s, 0) for s in (-1, 1)]
    x += [(0, 0, s) for s in (-1, 1)]
    rows = rips_directional_points(x, x, max_dim=2, modulus=47)
    assert [r for r in rows if r.dim == 2] == [
        DirectionalBar(2, sqrt(2), 2, sqrt(2), 2, 0)
    ]


def test_extremes_without_intermediate_underflow_or_overflow():
    tiny = 2.0**-1074
    huge = 2.0**1023
    rows = rips_directional_points([[0], [tiny]], [[0], [-huge]])
    assert rows[0] == DirectionalBar(0, 0, tiny, 0, -huge, 0)
    with pytest.raises(OverflowError):
        rips_directional_points([[huge], [-huge]], [[0], [0]])


def test_empty_singleton_and_invalid_inputs():
    assert rips_directional_points([], []) == []
    assert rips_directional_points([[1]], [[0]]) == [(0, 0, inf, 0, None, 0)]
    with pytest.raises(ValueError, match="shape"):
        rips_directional_points([[1]], [[0, 1]])
    with pytest.raises(ValueError, match="finite"):
        rips_directional_points([[1]], [[inf]])


def _edge(x, v, i, j):
    def squared(s, t):
        return sum(
            (s * (a - b) + t * (u - w)) ** 2
            for a, b, u, w in zip(x[i], x[j], v[i], v[j])
        )

    # The centered difference at -1 and 1 is exact for squared distance.
    with localcontext() as ctx:
        ctx.prec = 50
        length = Decimal(squared(1, 0)).sqrt()
        slope = (squared(1, 1) - squared(1, -1)) // 2
        rate = slope / (2 * length) if length else Decimal(squared(0, 1)).sqrt()
    return (i, j, squared(4096, 1)), (float(length), float(rate))


def _expected(x, v, p):
    # Each squared distance has integer coefficients of magnitude at most
    # 1800. At t = 1/4096 the tail of a difference after its first nonzero
    # term is smaller than that term. The scaled integers fit in 53 bits.
    assert all(len(row) <= 9 and max(map(abs, row)) <= 5 for row in x + v)
    edges, ends = zip(*(_edge(x, v, i, j) for i, j in combinations(range(len(x)), 2)))
    for bar in oracle(len(x), edges, max_dim=2, modulus=p):
        a, u = (0, 0) if bar.birth_edge is None else ends[bar.birth_edge]
        b, w = (inf, None) if bar.death_edge is None else ends[bar.death_edge]
        order = 0 if a != b else 1 if u != w else 2
        yield bar.dim, a, b, u, w, order


def _symmetric_motions(d):
    n = 2 * d
    axes = [tuple(s * (i == j) for i in range(d)) for j in range(d) for s in (-1, 1)]
    basis = [tuple(int(i == j) for i in range(n)) for j in range(n)]
    yield axes, axes
    yield [(0,) * d] * n, axes
    yield basis, [tuple(-z for z in basis[i ^ 1]) for i in range(n)]
    yield [e + (0,) * d for e in basis], [(0,) * n + a for a in axes]


def _point_motions():
    rng = Random(12791)
    for _ in range(20):
        n, d = rng.randint(4, 7), rng.randint(1, 4)
        x = [[rng.randint(-1, 1) for _ in range(d)] for _ in range(n)]
        yield x, [[rng.randint(-2, 2) for _ in range(d)] for _ in range(n)]

    yield from _symmetric_motions(2)
    yield from _symmetric_motions(3)
    # Two equal intervals with opposite velocities.
    x = [(u + shift, w) for shift in (-4, 4) for u, w in SQUARE]
    yield x, SQUARE + [(-u, -w) for u, w in SQUARE]


def test_integer_point_motions():
    for x, v in _point_motions():
        for p in (2, 3, 17):
            actual = rips_directional_points(x, v, max_dim=2, modulus=p)
            assert sorted(actual) == sorted(_expected(x, v, p)), (x, v, p)


def test_linear_opening_with_both_rates_rounded_to_zero():
    u = 2.0**-1074
    points = [(3*x, 3*y, 2*z, 2*z, z) for x, y, z in TETRA]
    velocities = [(0, 0, 0, 0, -z*u) for _, _, z in TETRA]
    assert _loops(points, velocities) == [
        DirectionalBar(1, sqrt(72), sqrt(72), -0.0, 0.0, 1)
    ]


@pytest.mark.parametrize("k,expected", [(-1, -0.0), (3, 2.0**-1073), (2**53 - 1, float_info.min)])
def test_velocity_midpoints_round_to_even(k, expected):
    x = [(0,) * 4, (1,) * 4]
    v = [(0,) * 4, (k * 2.0**-1074, 0, 0, 0)]
    rate = rips_directional_points(x, v)[0].death_velocity
    assert rate == expected
    assert copysign(1, rate) == copysign(1, expected)


def test_overflow_applies_only_to_returned_endpoints_and_velocities():
    x = [[float_info.max], [-2.0**969]]
    fixed = [[0], [0]]
    assert rips_directional_points(x, fixed)[0].death == float_info.max
    x[1] = [-2.0**970]
    with pytest.raises(OverflowError, match="float64"):
        rips_directional_points(x, fixed)
    v = [[2.0**1023], [-2.0**1023]]
    with pytest.raises(OverflowError, match="float64"):
        rips_directional_points([[0], [1]], v)
    rows = rips_directional_points(x, v, threshold=0)
    assert [row.death for row in rows] == [inf, inf]


def test_motion_at_a_fixed_threshold():
    x = [(0, 0), (1, 0)]
    with pytest.raises(ValueError, match="threshold"):
        rips_directional_points(x, [(0, 0), (0, 1)], threshold=1)
    inward = [(0, 0), (-1, 0)]
    assert rips_directional_points(x, inward, threshold=1)[0].death_velocity == -1
    # The exact length exceeds one even though its float64 value is one.
    x[1] = (1, 2.0**-1074)
    bars = rips_directional_points(x, [(0, 0)] * 2, threshold=1)
    assert [row.death for row in bars] == [inf, inf]


def test_step_checks_entry_but_ignores_reordering_above_the_cutoff():
    x, v = [[0], [2], [5]], [[0], [0], [-2]]
    rows = rips_directional_points(x, v, threshold=1, check_through=0.75)
    assert [row.death for row in rows] == [inf] * 3
    with pytest.raises(ValueError, match="meet"):
        rips_directional_points(x, v, check_through=0.75)
    for step in (1, 4):
        with pytest.raises(ValueError, match="meet"):
            rips_directional_points(x, v, threshold=1, check_through=step)


def test_step_rejects_interior_tangency_even_below_the_smallest_float():
    with pytest.raises(ValueError, match="meet"):
        rips_directional_points([[0], [1]], [[0], [-1]], check_through=2)
    tiny = 2.0**-1074
    with pytest.raises(ValueError, match="meet"):
        rips_directional_points([[0], [tiny]], [[0], [-2.0**1023]], check_through=tiny)


def test_exact_step_does_not_round_below_a_collision():
    x, v = [[0], [1]], [[0], [-3]]
    # The nearest float lies strictly below the collision at 1/3.
    rips_directional_points(x, v, check_through=1 / 3)
    for step in (Fraction(1, 3), Fraction(1, 3) + Fraction(1, 10**100), 10**400):
        with pytest.raises(ValueError, match="meet"):
            rips_directional_points(x, v, check_through=step)


@pytest.mark.parametrize("step", [0, -1, True, inf, nan, np.timedelta64(1, "ns")])
def test_step_validation_on_empty_input(step):
    with pytest.raises(ValueError, match="check_through"):
        rips_directional_points([], [], check_through=step)


@pytest.mark.parametrize("threshold", [-1, nan, np.timedelta64(1, "ns")])
def test_invalid_threshold_for_empty_motion(threshold):
    with pytest.raises(ValueError, match="threshold"):
        rips_directional_points([], [], threshold=threshold)
