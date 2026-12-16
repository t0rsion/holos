"""Tests for batched persistence summaries."""

import itertools
import math
import sys
from functools import partial

import numpy as np
import pytest

import holos_tda


SQUARE = np.array(
    [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]], dtype=np.float64
)
_BATCH_SOLVERS = (holos_tda.rips_points_batch, partial(holos_tda.rips_lifetimes, k=1))


def _projective_plane_points():
    facets = (
        (0, 1, 2),
        (0, 1, 3),
        (0, 2, 4),
        (0, 3, 5),
        (0, 4, 5),
        (1, 2, 5),
        (1, 3, 4),
        (1, 4, 5),
        (2, 3, 4),
        (2, 3, 5),
    )
    faces = sorted(
        {
            face
            for facet in facets
            for size in range(1, len(facet) + 1)
            for face in itertools.combinations(facet, size)
        },
        key=lambda face: (len(face), face),
    )
    adjacency = np.zeros((len(faces), len(faces)), dtype=np.float64)
    for i, left in enumerate(faces):
        for j in range(i + 1, len(faces)):
            right = faces[j]
            if len(left) < len(right) and set(left).issubset(right):
                adjacency[i, j] = adjacency[j, i] = 1.0

    # The face poset gives a flag subdivision of RP2, whose H1 is Z/2.
    diagonal = int(adjacency.sum(axis=1).max()) + 1
    gram = diagonal * np.eye(len(faces)) + adjacency
    return np.linalg.cholesky(gram), math.sqrt(2 * diagonal - 1)


def test_lifetimes_sort_finite_bars_and_zero_pad():
    clouds = [[[0.0], [1.0], [4.0], [10.0]], [[0.0], [3.0]], []]
    batch = holos_tda.rips_points_batch(clouds, max_dim=1)

    lifetimes = batch.lifetimes(np.int64(4), dim=np.int64(0))
    assert lifetimes.dtype == np.float64
    assert lifetimes.shape == (3, 4)
    np.testing.assert_array_equal(lifetimes[0], [6.0, 3.0, 1.0, 0.0])
    np.testing.assert_array_equal(lifetimes[1], [3.0, 0.0, 0.0, 0.0])
    np.testing.assert_array_equal(lifetimes[2], np.zeros(4))


def test_betti_uses_half_open_bars_and_preserves_scale_order():
    batch = holos_tda.rips_points_batch([SQUARE], max_dim=1)
    h1 = next(bar for bar in batch[0] if bar[0] == 1)
    scales = np.array([2.0, 0.0, h1[1], h1[1], h1[2]])

    h0_betti = batch.betti(scales, dim=0)
    h1_betti = batch.betti(scales, dim=1)
    assert np.issubdtype(h0_betti.dtype, np.integer)
    assert h0_betti.shape == h1_betti.shape == (1, len(scales))
    np.testing.assert_array_equal(h0_betti[0], [1, 4, 1, 1, 1])
    np.testing.assert_array_equal(h1_betti[0], [0, 0, 1, 1, 0])


def test_empty_clouds_have_zero_betti_numbers():
    batch = holos_tda.rips_points_batch([[], [[0.0]]], max_dim=1)
    np.testing.assert_array_equal(
        batch.betti([0.0, 1.0], dim=0), [[0, 0], [1, 1]]
    )
    np.testing.assert_array_equal(
        batch.lifetimes(2, dim=0), [[0.0, 0.0], [0.0, 0.0]]
    )


def test_threshold_keeps_disconnected_components_essential():
    cloud = [[0.0], [1.0], [4.0]]
    batch = holos_tda.rips_points_batch([cloud], max_dim=1, threshold=1.0)

    h0 = batch[0][batch[0][:, 0] == 0]
    assert np.count_nonzero(np.isinf(h0[:, 2])) == 2
    np.testing.assert_array_equal(batch.lifetimes(3, dim=0), [[1.0, 0.0, 0.0]])
    np.testing.assert_array_equal(batch.betti([0.0, 1.0], dim=0), [[3, 2]])
    with pytest.raises(ValueError):
        batch.betti([1.01], dim=0)

    unbounded = holos_tda.rips_points_batch([cloud], max_dim=0)
    np.testing.assert_array_equal(unbounded.betti([100.0], dim=0), [[1]])


def test_betti_observes_coefficient_field():
    points, cutoff = _projective_plane_points()
    clouds = [points]
    results = {
        modulus: holos_tda.rips_points_batch(
            clouds, max_dim=1, threshold=cutoff, modulus=modulus
        )
        for modulus in (2, 3)
    }

    assert results[2].betti([cutoff], dim=1)[0, 0] == 1
    assert results[3].betti([cutoff], dim=1)[0, 0] == 0


def test_empty_batch_summaries_keep_the_batch_axis():
    batch = holos_tda.rips_points_batch([], max_dim=1)
    assert batch.lifetimes(3, dim=1).shape == (0, 3)
    assert batch.betti([1.0, 0.0, 1.0], dim=0).shape == (0, 3)
    assert batch.betti([], dim=0).shape == (0, 0)


@pytest.mark.parametrize("k", [0, -1, 1.5, True, np.bool_(False)])
def test_lifetimes_reject_nonpositive_or_noninteger_k(k):
    batch = holos_tda.rips_points_batch([SQUARE], max_dim=1)
    with pytest.raises(ValueError):
        batch.lifetimes(k)


@pytest.mark.parametrize("dim", [-1, 2, 1.5, True, np.bool_(False)])
def test_summaries_reject_invalid_dimensions(dim):
    batch = holos_tda.rips_points_batch([SQUARE], max_dim=1)
    with pytest.raises(ValueError):
        batch.lifetimes(1, dim=dim)
    with pytest.raises(ValueError):
        batch.betti([0.0], dim=dim)


@pytest.mark.parametrize(
    "scales",
    [
        [[0.0, 1.0]],
        [float("nan")],
        [float("inf")],
        [-0.1],
        np.array([True]),
        [True, 0.0],
        [1, np.bool_(False)],
        np.array([1.0 + 0.0j]),
        np.ma.array([1.0], mask=[True]),
    ],
)
def test_betti_rejects_invalid_scales(scales):
    batch = holos_tda.rips_points_batch([SQUARE], max_dim=1)
    with pytest.raises(ValueError):
        batch.betti(scales)


def test_lifetimes_only_match_packed_and_chunked_outputs():
    rng = np.random.default_rng(1883)
    clouds = rng.normal(size=(7, 19, 3))
    for dim, modulus in [(0, 2), (1, 3), (2, 47)]:
        opts = dict(dim=dim, modulus=modulus, n_jobs=4)
        diagrams = holos_tda.rips_points_batch(clouds, max_dim=dim, modulus=modulus)
        for k in (1, 2, 16, 19):
            actual = holos_tda.rips_lifetimes(clouds, np.int64(k), **opts)
            reference = diagrams.lifetimes(k, dim=dim)
            assert actual.flags.c_contiguous and actual.flags.writeable
            assert actual.dtype == np.float64 and actual.shape == (len(clouds), k)
            assert actual.tobytes() == reference.tobytes()
            pieces = [holos_tda.rips_lifetimes(x, k, **opts) for x in (clouds[:-1], clouds[-1:])]
            assert np.concatenate(pieces).tobytes() == reference.tobytes()


def test_lifetimes_only_omit_survivors_and_pad_missing_rows():
    diagonal = math.sqrt(2.0)
    cutoff = np.nextafter(diagonal, 0.0)
    clouds = [[], SQUARE, [[0.0], [0.0]]]
    h0 = holos_tda.rips_lifetimes(iter(clouds), 2, dim=0)
    np.testing.assert_array_equal(h0, [[0, 0], [1, 1], [0, 0]])
    assert not holos_tda.rips_lifetimes(clouds, 2, threshold=cutoff).any()
    h1 = holos_tda.rips_lifetimes(clouds, 2, threshold=diagonal)
    np.testing.assert_array_equal(h1, [[0, 0], [diagonal - 1, 0], [0, 0]])
    assert holos_tda.rips_lifetimes([], 2).shape == (0, 2)
    batch = holos_tda.rips_points_batch([SQUARE], threshold=diagonal, keep_source=True)
    row = batch.lifetime_rows(1)[0, 0]
    assert batch.h1_witness(0, row).interval == (1.0, diagonal)
    assert batch.lifetimes(2)[0].tobytes() == h1[1].tobytes()


@pytest.mark.parametrize("k", [0, -1, 1.5, True, np.timedelta64(1, "s"), 2**62])
def test_lifetimes_only_check_width_before_reading_clouds(k):
    def samples():
        raise AssertionError("read an input before checking k")
        yield

    with pytest.raises((ValueError, OverflowError), match="k"):
        holos_tda.rips_lifetimes(samples(), k)


def test_lifetime_output_overflow_precedes_cloud_conversion():
    for samples in ([SQUARE, [[1, 2], [3]]], np.stack([SQUARE, SQUARE])):
        with pytest.raises(OverflowError):
            holos_tda.rips_lifetimes(samples, sys.maxsize // 8)


@pytest.mark.parametrize("options", [{"modulus": 4}, {"threshold": math.nan}])
def test_batch_option_errors_do_not_depend_on_the_first_cloud(options):
    for solve in _BATCH_SOLVERS:
        with pytest.raises(ValueError) as empty:
            solve([], **options)
        with pytest.raises(ValueError) as nonempty:
            solve([SQUARE], **options)
        assert str(nonempty.value) == str(empty.value)


@pytest.mark.parametrize("options", [
    {"modulus": 4}, {"threshold": math.nan}, {"threshold": -0.1}, {"dim": False},
    {"dim": -1}, {"dim": 0.5}, {"n_jobs": 0},
])
def test_lifetimes_only_validate_empty_input(options):
    for empty in ([], iter(())):
        with pytest.raises(ValueError):
            holos_tda.rips_lifetimes(empty, 1, **options)


def test_lifetimes_only_name_the_first_invalid_cloud():
    clouds = np.zeros((5, 3, 2))
    clouds[[1, 4], 0, 0] = math.nan
    with pytest.raises(ValueError, match="cloud 1"):
        holos_tda.rips_lifetimes(clouds, 2, n_jobs=3)


@pytest.mark.parametrize("dtype", ["float32", "int32", ">f8"])
def test_lifetime_blocks_preserve_order_and_global_errors(monkeypatch, dtype):
    from holos_tda import batch

    monkeypatch.setattr(batch, "_BLOCK_ROWS", 3)
    samples = np.random.default_rng(81).integers(0, 4, size=(11, 15, 2))
    samples = samples.astype(dtype)[:, ::-1]
    for dim in (0, 1):
        expected = holos_tda.rips_points_batch(samples, max_dim=dim).lifetimes(2, dim=dim)
        actual = holos_tda.rips_lifetimes(samples, 2, dim=dim, n_jobs=3)
        assert actual.tobytes() == expected.tobytes()
    clouds = samples.astype(float)
    clouds[[5, 7, 8], 0, 0] = math.nan
    with pytest.raises(ValueError, match="cloud 5"):
        holos_tda.rips_lifetimes(clouds, 2, n_jobs=3)


def test_lifetime_blocks_preserve_empty_shapes_and_ragged_validation():
    assert holos_tda.rips_lifetimes(iter(()), 2).shape == (0, 2)
    assert holos_tda.rips_lifetimes(np.empty((0, 3, 2)), 2).shape == (0, 2)
    empty = holos_tda.rips_lifetimes(np.empty((3, 0, 2)), 2)
    assert empty.shape == (3, 2) and not empty.any()
    with pytest.raises(ValueError, match="cloud 0"):
        holos_tda.rips_lifetimes(np.empty((3, 2, 0)), 2)
    with pytest.raises(ValueError, match="cloud 0"):
        holos_tda.rips_lifetimes([[[math.nan]], [[1, 1], [2]]], 2)


@pytest.mark.parametrize("source", [list, tuple, iter])
def test_ragged_lifetime_blocks_match_the_diagrams(monkeypatch, source):
    from holos_tda import batch

    monkeypatch.setattr(batch, "_BLOCK_ROWS", 2)
    samples = [[], np.empty((0, 3)), SQUARE[::-1].astype(">f8"), [[0], [3]], 2 * SQUARE]
    for dim in (0, 1):
        diagrams = holos_tda.rips_points_batch(samples, max_dim=dim, modulus=3)
        actual = holos_tda.rips_lifetimes(source(samples), 4, dim=dim, modulus=3, n_jobs=2)
        assert actual.flags.c_contiguous and actual.flags.writeable
        assert actual.shape == (len(samples), 4) and actual.dtype == np.float64
        assert actual.tobytes() == diagrams.lifetimes(4, dim=dim).tobytes()


@pytest.mark.parametrize("source", [list, iter])
@pytest.mark.parametrize("rows", [2, 7])
def test_ragged_lifetimes_report_the_first_bad_cloud(monkeypatch, source, rows):
    from holos_tda import batch

    monkeypatch.setattr(batch, "_BLOCK_ROWS", rows)
    samples = [SQUARE, [], SQUARE, [[math.nan]], [[math.inf]]]
    with pytest.raises(ValueError, match="cloud 3"):
        holos_tda.rips_lifetimes(source(samples), 2, n_jobs=2)
    for bad in ([[1, 2], [3]], np.ma.array(SQUARE, mask=True), SQUARE.astype(complex)):
        with pytest.raises(ValueError, match="cloud 3"):
            holos_tda.rips_lifetimes(source(samples + [bad]), 2, n_jobs=2)
        with pytest.raises(ValueError, match="cloud 5"):
            holos_tda.rips_lifetimes(source([SQUARE] * 5 + [bad]), 2, n_jobs=2)


@pytest.mark.parametrize("solve", _BATCH_SOLVERS)
@pytest.mark.parametrize("rows", [1, 4])
def test_batch_blocks_report_failures_in_input_order(monkeypatch, solve, rows):
    from holos_tda import batch

    monkeypatch.setattr(batch, "_BLOCK_ROWS", rows)

    def samples(first):
        yield first
        raise OSError("failed to read the second cloud")

    with pytest.raises(ValueError, match="cloud 0"):
        solve(samples([[math.nan]]))
    with pytest.raises(OSError, match="second cloud"):
        solve(samples(SQUARE))
    with pytest.raises(ValueError, match="modulus"):
        solve(samples([[1, 2], [3]]), modulus=4)
    masked = np.ma.array([SQUARE, SQUARE], mask=False)
    masked[1, 0, 0] = np.ma.masked
    with pytest.raises(ValueError, match="cloud 1"):
        solve(masked)


@pytest.mark.parametrize("solve", _BATCH_SOLVERS)
@pytest.mark.parametrize("jobs", [1, 2])
def test_failed_batch_block_stops_consuming_input(monkeypatch, solve, jobs):
    from holos_tda import batch

    # Each cloud exceeds the byte target, so a block holds one cloud per worker.
    monkeypatch.setattr(batch, "_BLOCK_BYTES", 1)
    samples = [SQUARE, SQUARE, [[math.nan]], [[math.inf]], SQUARE]
    source = iter(samples)
    with pytest.raises(ValueError, match="cloud 2"):
        solve(source, n_jobs=jobs)
    assert next(source) is samples[2 + jobs]


def _transfer_sizes(monkeypatch, name="rips_lifetimes"):
    sizes = []
    solve = getattr(holos_tda._core, name)

    def observe(blocks, *args):
        def measured():
            for block in blocks:
                sizes.append(sum(len(buf) for buf, _, _ in block))
                yield block

        return solve(measured(), *args)

    monkeypatch.setattr(holos_tda._core, name, observe)
    return sizes


def test_stream_copies_one_block_at_a_time(monkeypatch):
    from holos_tda import batch

    monkeypatch.setattr(batch, "_BLOCK_BYTES", 2 * SQUARE.nbytes)
    sizes = _transfer_sizes(monkeypatch)

    class Samples:
        def __len__(self):
            raise AssertionError("the source has no usable count")

        def __iter__(self):
            work = np.empty_like(SQUARE)
            for i in range(5):
                assert i < sum(sizes) // SQUARE.nbytes + 2
                work[:] = (i + 1) * SQUARE
                yield work

    expected = holos_tda.rips_points_batch([i * SQUARE for i in range(1, 6)])
    actual = holos_tda.rips_lifetimes(Samples(), 2, n_jobs=2)
    assert [size // SQUARE.nbytes for size in sizes] == [2, 2, 1]
    assert actual.tobytes() == expected.lifetimes(2).tobytes()

    sizes = _transfer_sizes(monkeypatch, "rips_points_batch")
    streamed = holos_tda.rips_points_batch(Samples(), n_jobs=2, keep_source=True)
    assert [size // SQUARE.nbytes for size in sizes] == [2, 2, 1]
    assert streamed.bars.tobytes() == expected.bars.tobytes()
    assert streamed.offsets.tobytes() == expected.offsets.tobytes()
    for i, row in enumerate(streamed.lifetime_rows(1)[:, 0]):
        proof = streamed.h1_witness(i, row)
        holos_tda.verify_persistent_class(proof.artifact, points=(i + 1) * SQUARE)


def test_lifetime_blocks_keep_padding_and_a_final_singleton(monkeypatch):
    from holos_tda import batch

    monkeypatch.setattr(batch, "_BLOCK_BYTES", 2 * SQUARE.nbytes)
    samples = np.stack([SQUARE, SQUARE, SQUARE, SQUARE, 2 * SQUARE])
    expected = holos_tda.rips_points_batch(samples).lifetimes(7)
    for jobs in (1, 2):
        actual = holos_tda.rips_lifetimes(samples, 7, n_jobs=jobs)
        assert actual.tobytes() == expected.tobytes()


@pytest.mark.parametrize("count", [1, 3])
def test_lifetime_buffer_checks_the_requested_row_count(count):
    samples = np.stack([SQUARE, SQUARE])
    blocks = [(samples.tobytes(), *samples.shape[1:])]
    with pytest.raises(ValueError, match="cloud count"):
        holos_tda._core.rips_lifetimes([blocks], count, 2, (1, None, 2, 2))


def test_memory_mapped_clouds_cross_the_native_boundary_in_blocks(tmp_path, monkeypatch):
    from holos_tda import batch

    path = tmp_path / "clouds.npy"
    data = np.stack([i * SQUARE for i in range(1, 8)]).astype("f4")
    np.save(path, data)
    mapped = np.load(path, mmap_mode="r")[:, ::-1]
    expected = holos_tda.rips_lifetimes(data[:, ::-1], 2)
    monkeypatch.setattr(batch, "_BLOCK_BYTES", 3 * SQUARE.nbytes)
    sizes = _transfer_sizes(monkeypatch)
    actual = holos_tda.rips_lifetimes(mapped, 2, n_jobs=2)
    assert actual.tobytes() == expected.tobytes()
    assert max(sizes) <= 3 * SQUARE.nbytes

    sizes = _transfer_sizes(monkeypatch, "rips_points_batch")
    kept = holos_tda.rips_points_batch(data[:, ::-1], keep_source=True)
    streamed = holos_tda.rips_points_batch(mapped, n_jobs=2)
    assert streamed.bars.tobytes() == kept.bars.tobytes()
    assert streamed.offsets.tobytes() == kept.offsets.tobytes()
    assert max(sizes) <= 3 * SQUARE.nbytes
