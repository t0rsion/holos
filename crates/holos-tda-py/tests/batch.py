"""Tests for batched point-cloud persistence."""

import math

import numpy as np
import pytest

import holos_tda


SQUARE = np.array([[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]])
OCTAHEDRON = np.array(
    [
        [1.0, 0.0, 0.0],
        [-1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, -1.0, 0.0],
        [0.0, 0.0, 1.0],
        [0.0, 0.0, -1.0],
    ]
)


def _assert_layout(batch, expected):
    flat = np.concatenate(expected) if expected else np.empty((0, 3), dtype=np.float64)
    assert len(batch) == len(expected)
    assert batch.bars.dtype == np.float64
    assert batch.offsets.dtype == np.intp
    for values in (batch.bars, batch.offsets):
        assert not values.flags.writeable
        with pytest.raises(ValueError):
            values.setflags(write=True)
    np.testing.assert_array_equal(batch.bars, flat)
    np.testing.assert_array_equal(
        batch.offsets,
        np.cumsum([0] + [len(rows) for rows in expected]),
    )


def _assert_matches(clouds, **options):
    batch = holos_tda.rips_points_batch(clouds, **options)
    expected = [
        np.asarray(holos_tda.rips_points(cloud, **options), dtype=np.float64).reshape(-1, 3)
        for cloud in clouds
    ]
    _assert_layout(batch, expected)
    for index, rows in enumerate(expected):
        result = batch[index]
        assert not result.flags.writeable
        np.testing.assert_array_equal(result, rows)
        np.testing.assert_array_equal(batch[index - len(clouds)], rows)
        if result.size:
            assert np.shares_memory(result, batch.bars)
    return batch


def test_ragged_iterable_matches_scalar_and_supports_empty_clouds(monkeypatch):
    from holos_tda import batch

    monkeypatch.setattr(batch, "_BLOCK_ROWS", 2)
    clouds = [SQUARE, [], np.empty((0, 2)), [[0], [1], [3]], [], [], OCTAHEDRON]
    options = dict(max_dim=2, modulus=3)
    expected = _assert_matches(clouds, **options)
    streamed = holos_tda.rips_points_batch(iter(clouds), n_jobs=2, **options)
    kept = holos_tda.rips_points_batch(clouds, keep_source=True, **options)
    for actual in (streamed, kept):
        assert actual.bars.tobytes() == expected.bars.tobytes()
        assert actual.offsets.tobytes() == expected.offsets.tobytes()


def test_ragged_cloud_reads_a_coordinate_before_the_next_point():
    def points():
        cell = np.empty(())
        for x in (0., 1., 3.):
            cell[()] = x
            yield (cell,)

    lengths = holos_tda.rips_lifetimes(iter([[], points()]), 2, dim=0)
    np.testing.assert_array_equal(lengths, [[0., 0.], [2., 1.]])


def test_strided_cloud_array_matches_scalar():
    storage = np.empty((2, 4, 4), dtype=np.float64)
    clouds = storage[:, :, ::2]
    clouds[0] = SQUARE
    clouds[1] = [[0.0, 0.0], [2.0, 0.0], [2.0, 1.0], [0.0, 1.0]]
    assert not clouds.flags.c_contiguous

    batch = _assert_matches(clouds, max_dim=1)
    h1 = batch[0][batch[0][:, 0] == 1]
    np.testing.assert_array_equal(h1, [[1.0, 1.0, math.sqrt(2.0)]])


@pytest.mark.parametrize("dtype", [">f8", "f4", ">i4", "u1", "bool"])
def test_rectangular_transfer_respects_dtype_strides_and_sample_order(dtype):
    clouds = np.stack([SQUARE, 3 * SQUARE, SQUARE * [2, 1]]).astype(dtype)
    _assert_matches(clouds[::-1, ::-1, :], n_jobs=2)
    _assert_matches(np.broadcast_to(clouds[0], clouds.shape))


def test_rectangular_transfer_retains_first_invalid_cloud_index():
    clouds = np.stack([SQUARE] * 4)
    clouds[2:, 0, 0] = np.nan
    with pytest.raises(ValueError, match="cloud 2"):
        holos_tda.rips_points_batch(clouds, n_jobs=2)


@pytest.mark.parametrize("modulus", [2, 3])
def test_h0_through_h2_match_scalar_over_each_field(modulus):
    batch = _assert_matches([OCTAHEDRON], max_dim=2, modulus=modulus)
    h2 = batch[0][batch[0][:, 0] == 2]
    np.testing.assert_array_equal(h2, [[2.0, math.sqrt(2.0), 2.0]])


@pytest.mark.parametrize("n_jobs", [1, 2, -1])
def test_worker_counts_match_scalar(n_jobs):
    _assert_matches([SQUARE, OCTAHEDRON], max_dim=2, modulus=3, n_jobs=n_jobs)


def test_threshold_cutoff_keeps_unfinished_bars_infinite():
    batch = _assert_matches([SQUARE], max_dim=1, threshold=1.0)
    h1 = batch[0][batch[0][:, 0] == 1]
    np.testing.assert_array_equal(h1[:, :2], [[1.0, 1.0]])
    assert math.isinf(h1[0, 2])


def test_empty_batches_have_empty_bars_and_one_offset():
    _assert_matches([], max_dim=1)
    _assert_layout(holos_tda.rips_points_batch(iter(())), [])
    _assert_matches(np.empty((0, 4, 2)), max_dim=1)
    _assert_matches(np.empty((2, 0, 2)))


def test_reject_invalid_diagram_indices():
    batch = holos_tda.rips_points_batch([SQUARE])
    for i in (-2, 1):
        with pytest.raises(IndexError):
            batch[i]
    for i in (True, 0.5):
        with pytest.raises(TypeError):
            batch[i]


@pytest.mark.parametrize("shape", [(3,), (0, 2), (2, 3), (2, 3, 1, 1)])
def test_batch_array_requires_three_dimensions(shape):
    with pytest.raises(ValueError):
        holos_tda.rips_points_batch(np.empty(shape))


@pytest.mark.parametrize("invalid", [np.full((2, 2), np.nan), [1.0], np.empty((1, 0))])
def test_invalid_cloud_reports_its_zero_based_index(invalid):
    clouds = [SQUARE, invalid, [[np.inf]], [[np.nan]]]
    with pytest.raises(ValueError, match=r"cloud 1"):
        holos_tda.rips_points_batch(clouds, n_jobs=2)


def test_batch_rejects_masks_complex_values_and_nonfinite_coordinates():
    masked = np.ma.array(
        np.stack([SQUARE]), mask=np.zeros((1, 4, 2), dtype=bool)
    )
    masked.mask[0, 0, 0] = True
    complex_values = np.stack([SQUARE]).astype(np.complex128)
    nonfinite = np.stack([SQUARE])
    nonfinite[0, 1, 0] = np.inf

    for clouds in (masked, complex_values, nonfinite):
        with pytest.raises(ValueError):
            holos_tda.rips_points_batch(clouds)


@pytest.mark.parametrize(
    "options",
    [
        {"max_dim": -1},
        {"max_dim": 1.5},
        {"threshold": -1.0},
        {"threshold": math.nan},
        {"threshold": True},
        {"threshold": np.timedelta64(1, "s")},
        {"threshold": np.timedelta64(1, "ns")},
        {"modulus": 4},
        {"n_jobs": 0},
        {"n_jobs": -2},
    ],
)
def test_empty_batch_still_validates_options(options):
    with pytest.raises(ValueError):
        holos_tda.rips_points_batch([], **options)


@pytest.mark.parametrize("invalid", [True, np.array(2)])
def test_sparse_vertex_counts_and_index_dimensions_require_integers(invalid):
    for solve in (holos_tda.rips_sparse, holos_tda.rips_sparse_classes):
        with pytest.raises(ValueError, match="n must be an integer"):
            solve(invalid, [])
    with pytest.raises(ValueError, match="max_dim"):
        holos_tda.max_vertices(invalid)
    with pytest.raises(ValueError, match="modulus"):
        holos_tda.max_vertices(modulus=invalid)


@pytest.mark.parametrize("option", ["threshold", "max_dim"])
def test_scalar_and_batch_options_reject_durations(option):
    for solve, args in (
        (holos_tda.rips_points, (SQUARE,)),
        (holos_tda.rips_points_classes, (SQUARE,)),
        (holos_tda.rips_points_batch, ([SQUARE],)),
        (holos_tda.rips_condensed, ([1.0],)),
        (holos_tda.rips_condensed_classes, ([1.0],)),
        (holos_tda.rips_sparse, (2, [])),
        (holos_tda.rips_sparse_classes, (2, [])),
        (holos_tda.rips_cycles, (SQUARE,)),
        (holos_tda.rips_cycles_sparse, (2, [])),
    ):
        with pytest.raises(ValueError, match=option):
            solve(*args, **{option: np.timedelta64(1, "ns")})


@pytest.mark.parametrize("k", [1, 4])
def test_lifetime_rows_and_values_follow_stable_diagram_order(k):
    # The two rectangles give H1 intervals [4, 5) and [12, 13).
    tied = np.vstack((SQUARE * [4, 3], SQUARE * [12, 5] + [30, 0]))
    clouds = [SQUARE, [], [], tied, 12 * SQUARE, OCTAHEDRON]
    batch = holos_tda.rips_points_batch(clouds, max_dim=2, threshold=14, n_jobs=2)
    for dim in range(3):
        rows = batch.lifetime_rows(k, dim=dim)
        lengths = batch.lifetimes(k, dim=dim)
        for i, diagram in enumerate(batch):
            finite = [
                (j, death - birth)
                for j, (degree, birth, death) in enumerate(diagram)
                if degree == dim and math.isfinite(death)
            ]
            finite.sort(key=lambda pair: -pair[1])
            expected = (finite + [(-1, 0.0)] * k)[:k]
            assert list(zip(rows[i], lengths[i])) == expected
