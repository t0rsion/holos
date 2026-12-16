"""Smoke tests for basic Vietoris-Rips and persistence entry points."""

import math
import struct
import sys

import holos_tda

from smoke_utils import SQRT2, close, condensed_square, cycle, square


def run():
    _check_point_persistence()
    _check_witness()
    pd = _check_condensed_input()
    _check_sparse_input()
    _check_point_motion()
    _check_sparse_buffers()
    _check_explicit_complex()
    _check_explicit_integer_inputs()
    _check_thread_consistency(pd)
    _check_input_layouts()
    _check_max_vertices()


def _check_point_persistence():
    # Unit square from points: 4 H0 bars (one essential), one H1 bar [1, sqrt 2).
    bars = holos_tda.rips_points(square(), max_dim=1)
    _check_h0_bars(bars)
    _check_h1_bar(bars)


def _check_witness():
    artifact = holos_tda.persistent_class_points(square())["artifact"]
    witness = holos_tda.verify_persistent_class(artifact, points=square())
    assert isinstance(witness, holos_tda.H1Witness)
    assert witness.interval == (1.0, SQRT2)
    assert witness.cycle and witness.cocycle and witness.bounding_chain
    assert witness.restricted_cochain_factor(witness.cocycle, scale=1, modulus=2) == 1
    artifact = holos_tda.persistent_circular_points(square())["artifact"]
    checked = holos_tda.verify_persistent_coordinate(artifact, points=square())
    assert isinstance(checked, holos_tda.H1Coordinate)
    assert checked.phase == [0, 0.25, 0.5, 0.75]
    assert repr(checked).startswith("H1Coordinate(")


def _check_h0_bars(bars):
    assert len([b for b in bars if b[0] == 0]) == 4
    assert len([b for b in bars if b[0] == 0 and b[2] == math.inf]) == 1


def _check_h1_bar(bars):
    (h1,) = [b for b in bars if b[0] == 1]
    assert close(h1[1], 1.0) and close(h1[2], SQRT2)


def _check_condensed_input():
    # Condensed input follows SciPy pdist (upper-triangle) order. This n=4
    # asymmetric matrix distinguishes pdist order from lower-triangle order:
    # pdist [d01, d02, d03, d12, d13, d23] = [0.5, 0.5, 1, 10, 5, 6] gives H0
    # finite deaths [0.5, 0.5, 1]. A lower-triangle misread gives [0.5, 0.5, 5].
    bars = holos_tda.rips_condensed(
        [0.5, 0.5, 1.0, 10.0, 5.0, 6.0], max_dim=0)
    deaths = sorted(b[2] for b in bars if b[2] != math.inf)
    assert deaths == [0.5, 0.5, 1.0], deaths

    # pdist and points agree on the square.
    pd = condensed_square()
    assert holos_tda.rips_condensed(pd, max_dim=1) == holos_tda.rips_points(
        square(), max_dim=1
    )
    return pd


def _check_sparse_input():
    # Sparse 4-cycle: the hole never fills (no diagonals listed).
    bars = holos_tda.rips_sparse(4, cycle())
    (h1,) = [b for b in bars if b[0] == 1]
    assert close(h1[1], 1.0) and h1[2] == math.inf
    rows = holos_tda.rips_directional_sparse(4, cycle(), [0, 0, 1, 0])
    assert rows[-1] == holos_tda.DirectionalBar(1, 1.0, math.inf, 1.0, None, 0)
    _reject_fractional_sparse_vertices([(0.5, 1, 1.0)])


def _check_sparse_buffers():
    from holos_tda._core import SparseGraph

    assert SparseGraph(0, b"", 0).num_edges() == 0
    data = struct.pack("=6q3d", 2, 0, 1, 1, 1, 2, -0.0, 4.0, 0.0)
    graph = SparseGraph(4, data, 3)
    assert graph.num_edges() == 2
    assert graph.num_edges(0.0) == 1

    bad_labels = struct.pack("=6q3d", 1, 0, -3, 1, -2, 0, math.nan, 1.0, 0.0)
    for raw, count, message in [
        (data[:-1], 3, "buffer length"),
        (data + b"x", 3, "buffer length"),
        (b"", sys.maxsize, "overflows"),
        (b"", sys.maxsize // 8, "byte length overflows"),
        (bad_labels, 3, "vertex index must be non-negative, got -2"),
    ]:
        try:
            SparseGraph(4, raw, count)
        except ValueError as error:
            assert message in str(error), error
        else:
            raise AssertionError("malformed sparse input was accepted")


def _reject_fractional_sparse_vertices(triplets):
    try:
        holos_tda.rips_sparse(4, triplets)
    except (TypeError, ValueError) as error:
        assert "integer" in str(error), error
    else:
        raise AssertionError("fractional sparse vertices must be rejected")


def _check_explicit_complex():
    # The edges form a clique, but the explicit complex omits its 2-simplex.
    explicit_triangle_boundary = [([vertex], 0.0) for vertex in range(3)] + [
        ([0, 1], 1.0), ([0, 2], 1.0), ([1, 2], 1.0),
    ]
    explicit = holos_tda.compile_explicit_persistence(
        explicit_triangle_boundary, max_dim=1, modulus=3)
    assert explicit["artifact"].startswith(b"HOLOSEXP")
    (h1,) = [bar for bar in explicit["bars"] if bar[0] == 1]
    assert h1[1] == 1.0 and h1[2] == math.inf


def _check_explicit_integer_inputs():
    point = [([0], 0.0)]
    try:
        holos_tda.compile_explicit_persistence(point, max_dim=100)
    except ValueError as error:
        assert "max_dim exceeds the certificate limit" in str(error), error
    else:
        raise AssertionError("accepted a dimension above the certificate limit")
    for simplices, options, field in (
        ([([0.5], 0.0)], {}, "simplex 0 vertex label"),
        ([([False], 0.0)], {}, "simplex 0 vertex label"),
        (point, {"max_dim": 1.5}, "max_dim"),
        (point, {"modulus": 3.5}, "modulus"),
    ):
        try:
            holos_tda.compile_explicit_persistence(simplices, **options)
        except ValueError as error:
            assert f"{field} must be an integer" in str(error), error
        else:
            raise AssertionError(f"accepted invalid {field}")


def _check_thread_consistency(pd):
    # n_jobs=2 and n_jobs=-1 yield the identical diagram through every entry point.
    sq = square()
    expected_sq = holos_tda.rips_points(sq, max_dim=1)
    assert holos_tda.rips_points(sq, max_dim=1, n_jobs=2) == expected_sq
    assert holos_tda.rips_points(sq, max_dim=1, n_jobs=-1) == expected_sq
    expected_pd = holos_tda.rips_condensed(pd, max_dim=1)
    assert holos_tda.rips_condensed(pd, max_dim=1, n_jobs=2) == expected_pd
    assert holos_tda.rips_condensed(pd, max_dim=1, n_jobs=-1) == expected_pd
    cyc = cycle()
    expected_cyc = holos_tda.rips_sparse(4, cyc)
    assert holos_tda.rips_sparse(4, cyc, n_jobs=2) == expected_cyc
    assert holos_tda.rips_sparse(4, cyc, n_jobs=-1) == expected_cyc
    assert holos_tda.rips_sparse(4, cyc, factorization="force") == expected_cyc
    for invalid in (0, -2, True):
        try:
            holos_tda.rips_points(sq, max_dim=1, n_jobs=invalid)
        except ValueError:
            pass
        else:
            raise AssertionError(f"n_jobs={invalid!r} must raise ValueError")


def _check_input_layouts():
    try:
        import numpy as np
    except ImportError:
        return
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
    for candidate in (base, transposed, strided, f32):
        assert holos_tda.rips_points(candidate, max_dim=1) == expected
    _check_sparse_array_input(np)
    expected_point = holos_tda.compile_explicit_persistence(
        [([0], 0.0)], max_dim=0, modulus=3
    )
    assert holos_tda.compile_explicit_persistence(
        [(np.array([0], dtype=np.int64), 0.0)],
        max_dim=np.int64(0),
        modulus=np.int64(3),
    ) == expected_point


def _check_sparse_array_input(np):
    triplets = [(u, v, distance / 2) for u, v, distance in cycle()]
    strided = np.empty((len(triplets), 6), dtype=np.float64)[:, ::2]
    strided[:] = triplets
    assert not strided.flags["C_CONTIGUOUS"]
    assert holos_tda.rips_sparse(4, strided) == holos_tda.rips_sparse(4, triplets)
    strided[0, 1] = 1.5
    _reject_fractional_sparse_vertices(strided)


def _check_max_vertices():
    assert holos_tda.max_vertices(max_dim=2, modulus=2) == 145056
    assert holos_tda.max_vertices(max_dim=2, modulus=32749) == 10782
    assert holos_tda.max_vertices() == holos_tda.max_vertices(1, 2)
    try:
        holos_tda.max_vertices(max_dim=2, modulus=4)
    except ValueError:
        return
    raise AssertionError("a composite modulus must be rejected")


def _check_point_motion():
    x = [(0, 0), (1, 0), (1, 0), (0, 0)]
    v = [(0, 0), (0, 0), (0, 1), (0, 1)]
    rows = holos_tda.rips_directional_points(x, v, check_through=0.5)
    assert rows[-1] == holos_tda.DirectionalBar(1, 1, 1, 0, 0, 2)
