"""Trace lifetime features to independently checked H1 classes."""

import math

import numpy as np
import pytest

import holos_tda


def _square(side=1.0, x=0.0):
    return np.array(
        [[x, 0.0], [x + side, 0.0], [x + side, side], [x, side]],
        dtype=np.float64,
    )


def _double_square(side=1.0, x=0.0, gap=10.0):
    return np.vstack((_square(side, x), _square(side, x + gap)))


def _h1_row(batch, sample):
    rows = np.flatnonzero(batch[sample][:, 0] == 1)
    assert len(rows)
    return int(rows[0])


def _check_feature_rows(batch, sample, rows):
    assert rows.shape == (len(batch), 3)
    assert rows.dtype == np.int64
    assert rows[sample, 2] == -1
    diagram = batch[sample]
    lifetimes = batch.lifetimes(3)[sample]
    for slot, row in enumerate(rows[sample, :2]):
        dim, birth, death = diagram[row]
        assert dim == 1
        assert math.isfinite(death)
        assert lifetimes[slot] == death - birth


def _check_repeated_interval(batch, sample, rows):
    with pytest.raises(ValueError, match="basis_index"):
        batch.h1_witness(sample, rows[0])
    first = batch.h1_witness(sample, rows[0], basis_index=0)
    second = batch.h1_witness(sample, rows[0], basis_index=1)
    other = batch.h1_witness(sample, rows[1], basis_index=1)
    assert other.artifact == second.artifact
    with pytest.raises(ValueError, match="basis"):
        batch.h1_witness(sample, rows[1], artifact=first.artifact)
    assert first.interval == second.interval
    assert first.multiplicity == second.multiplicity == 2
    assert (first.basis_index, second.basis_index) == (0, 1)
    assert first.cycle != second.cycle
    assert first.class_id != second.class_id
    assert first.group_id == second.group_id


def test_h1_interval_groups_duplicate_rows_without_a_retained_source():
    batch = holos_tda.rips_points_batch(
        [_double_square()], max_dim=1, threshold=2.0
    )
    rows = np.flatnonzero(batch[0][:, 0] == 1)
    assert len(rows) == 2

    first, second = [batch.h1_interval(0, int(row)) for row in rows]

    assert first == second == holos_tda.H1Interval(0, 1.0, math.sqrt(2.0), 2)
    assert first.basis_indices == range(2)


def test_h1_interval_rejects_invalid_and_non_h1_rows_without_a_source():
    batch = holos_tda.rips_points_batch([_square()], max_dim=1)
    for row in [-1, True, 0.5, len(batch[0])]:
        with pytest.raises(IndexError, match="row must be a nonnegative index"):
            batch.h1_interval(0, row)

    h0_row = int(np.flatnonzero(batch[0][:, 0] == 0)[0])
    with pytest.raises(ValueError, match="selected row must be an H1 interval"):
        batch.h1_interval(0, h0_row)


@pytest.mark.parametrize("kind", ["rectangular", "ragged"])
def test_lifetime_rows_map_tied_loops_in_both_batch_layouts(kind):
    if kind == "rectangular":
        clouds = np.stack((_double_square(1.0), _double_square(1.5, x=20.0)))
        sample = -1
        batch = holos_tda.rips_points_batch(
            clouds, max_dim=1, threshold=2.5, modulus=5, keep_source=True
        )
    else:
        clouds = [_double_square(), [[0.0], [1.0], [2.0]]]
        sample = -2
        batch = holos_tda.rips_points_batch(
            clouds, max_dim=1, threshold=1.5, modulus=5, keep_source=True
        )

    rows = batch.lifetime_rows(3)
    _check_feature_rows(batch, sample, rows)
    assert 0 <= rows[sample, 0] < rows[sample, 1]
    _check_repeated_interval(batch, sample, rows[sample])


@pytest.mark.parametrize("rows", [1, 2])
def test_retained_sources_span_full_blocks_and_a_last_singleton(monkeypatch, rows):
    from holos_tda import batch

    monkeypatch.setattr(batch, "_BLOCK_ROWS", rows)
    clouds = np.stack([i * _square() for i in range(1, 6)]).astype(">f4")[:, ::-1]
    results = holos_tda.rips_points_batch(clouds, n_jobs=rows, keep_source=True)
    original = clouds.copy()
    clouds[:] = 0
    for i in range(-len(results), len(results)):
        proof = results.h1_witness(i, _h1_row(results, i))
        holos_tda.verify_persistent_class(proof.artifact, points=original[i])


def test_witness_is_immutable_and_uses_the_retained_source_snapshot():
    clouds = np.stack([_square()])
    batch = holos_tda.rips_points_batch(
        clouds, max_dim=1, threshold=2.0, modulus=5, keep_source=True
    )
    row = int(batch.lifetime_rows(1, dim=1)[0, 0])
    clouds[0, :, :] = 100.0

    witness = batch.h1_witness(0, row)
    assert witness.interval == (1.0, math.sqrt(2.0))
    assert witness.modulus == batch.modulus == 5
    assert witness.threshold == batch.threshold == 2.0
    assert isinstance(witness.artifact, bytes)
    assert witness.cycle and witness.bounding_chain
    with pytest.raises(AttributeError):
        witness.modulus = 3

    damaged = bytearray(witness.artifact)
    damaged[-1] ^= 1
    with pytest.raises(ValueError):
        batch.h1_witness(0, row, artifact=bytes(damaged))


def test_witness_requires_a_kept_source_and_rejects_invalid_rows():
    clouds = [_double_square(), _square()]
    batch = holos_tda.rips_points_batch(clouds, max_dim=1, keep_source=True)
    rows = batch.lifetime_rows(3, dim=1)
    assert rows[1, 2] == -1
    for index in [-1, True, 0.5, 1]:
        with pytest.raises(ValueError, match="basis_index"):
            batch.h1_witness(1, rows[1, 0], basis_index=index)
    for query in (batch.h1_witness, batch.h1_coordinate):
        for row in [-1, True, 0.5, len(batch[0])]:
            with pytest.raises(IndexError, match="row must be a nonnegative index"):
                query(0, row)
        with pytest.raises(ValueError, match="selected row must be an H1 interval"):
            query(0, int(np.flatnonzero(batch[0][:, 0] == 0)[0]))

    without_source = holos_tda.rips_points_batch([_square()], max_dim=1)
    row = _h1_row(without_source, 0)
    for query in (without_source.h1_witness, without_source.h1_coordinate):
        with pytest.raises(
            ValueError, match="checking an H1 row requires keep_source=True"
        ):
            query(0, row)


def _rhombus(cosine_numerator):
    cosine = cosine_numerator / 25.0
    sine = 24.0 / 25.0
    return np.array(
        [
            [0.0, 0.0],
            [1.0, 0.0],
            [1.0 + cosine, sine],
            [cosine, sine],
        ],
        dtype=np.float64,
    )


def _kept_witness(points, *, threshold, modulus=2):
    batch = holos_tda.rips_points_batch(
        [points], max_dim=1, threshold=threshold, modulus=modulus, keep_source=True
    )
    return batch, batch.h1_witness(0, _h1_row(batch, 0))


def test_supplied_artifact_binds_source_labels_field_and_cutoff():
    points = _rhombus(7)
    _, witness = _kept_witness(points, threshold=1.01)
    same, _ = _kept_witness(points.copy(), threshold=1.01)
    row = _h1_row(same, 0)
    assert same.h1_witness(0, row, artifact=witness.artifact).artifact == witness.artifact

    altered = _rhombus(-7)
    reordered = points[[0, 2, 1, 3]]
    for candidate, threshold, modulus in (
        (altered, 1.01, 2),
        (reordered, 1.01, 2),
        (points, 1.02, 2),
        (points, 1.01, 3),
    ):
        target, _ = _kept_witness(candidate, threshold=threshold, modulus=modulus)
        with pytest.raises(ValueError):
            target.h1_witness(0, _h1_row(target, 0), artifact=witness.artifact)


def test_supplied_artifact_must_match_the_selected_interval():
    points = np.vstack((_square(1.0), _square(2.0, x=10.0)))
    batch = holos_tda.rips_points_batch(
        [points], max_dim=1, threshold=3.0, keep_source=True
    )
    h1_rows = np.flatnonzero(batch[0][:, 0] == 1)
    assert len(h1_rows) == 2
    first = batch.h1_witness(0, int(h1_rows[0]))
    second = batch.h1_witness(0, int(h1_rows[1]))
    assert first.interval != second.interval
    with pytest.raises(ValueError):
        batch.h1_witness(0, int(h1_rows[1]), artifact=first.artifact)


def test_implicit_radius_binds_each_cloud_and_explicit_cutoffs_stay_distinct():
    x = np.stack([_square(), _square(3.0)])
    batch = holos_tda.rips_points_batch(x, keep_source=True)
    for i, row in enumerate(batch.lifetime_rows(1)[:, 0]):
        witness = batch.h1_witness(i, row)
        assert witness.threshold == witness.interval[1]
        assert witness.threshold == math.sqrt(2.0) * x[i, 1, 0]
        full = holos_tda.persistent_class_points(x[i])
        assert full["threshold"] is None
        with pytest.raises(ValueError, match="threshold"):
            batch.h1_witness(i, row, artifact=full["artifact"])

    batch, witness = _kept_witness(x[0], threshold=1.1)
    assert witness.threshold == 1.1 and witness.interval[1] == math.inf
    near = holos_tda.persistent_class_points(x[0], threshold=math.nextafter(1.1, math.inf))
    with pytest.raises(ValueError, match="threshold"):
        batch.h1_witness(0, _h1_row(batch, 0), artifact=near["artifact"])


def test_a_point_pair_at_infinite_distance_is_absent_from_the_source():
    a = 1e308
    points = [[a, 0], [0, a], [-a, 0], [0, -a]]
    batch, witness = _kept_witness(points, threshold=None)
    assert witness.threshold == math.inf and witness.edge_count == 4
    checked = holos_tda.verify_persistent_class(witness.artifact, points=points)
    assert checked.class_id == witness.class_id
    row = _h1_row(batch, 0)
    assert batch.h1_witness(0, row, artifact=checked.artifact).interval == witness.interval


def test_negative_sample_indices_do_not_alias_rectangular_sources():
    clouds = np.stack([_square(1.0), _square(2.0), _square(4.0)])
    batch = holos_tda.rips_points_batch(clouds, keep_source=True)
    rows = batch.lifetime_rows(1)
    for i in range(-len(batch), 0):
        witness = batch.h1_witness(i, rows[i, 0])
        assert witness.interval[0] == clouds[i, 1, 0]
    with pytest.raises(IndexError):
        batch.h1_witness(-4, rows[-1, 0])
    with pytest.raises(TypeError, match="keep_source"):
        holos_tda.rips_points_batch(clouds, keep_source="off")


def test_cycle_pairs_to_one_after_relabeling_two_equal_loops():
    rng = np.random.default_rng(170755)
    clouds = [rng.permutation(_double_square()) for _ in range(8)]
    batch = holos_tda.rips_points_batch(
        clouds, keep_source=True, threshold=2.5, modulus=5
    )
    for sample, (row,) in enumerate(batch.lifetime_rows(1)):
        for basis in (0, 1):
            proof = batch.h1_witness(sample, row, basis_index=basis)
            cycle = {(u, v): c for u, v, c in proof.cycle}
            value = sum(c * cycle.get((u, v), 0) for u, v, c in proof.cocycle)
            assert value % proof.modulus == 1


@pytest.mark.parametrize("scale", [1e-322, 1e-300, 1e300])
def test_source_distances_agree_at_extreme_scales(scale):
    rng = np.random.default_rng(170755)
    points = rng.normal(0, 0.025, size=(4, 7))
    points[:, :2] += _square()
    batch, checked = _kept_witness(points * scale, threshold=None)
    row = batch.lifetime_rows(1)[0, 0]
    assert row >= 0
    assert checked.interval == tuple(batch[0][row, 1:])


def test_coordinates_follow_the_selected_basis_and_component():
    batch = holos_tda.rips_points_batch(
        [_double_square()], threshold=2.0, modulus=47, keep_source=True
    )
    row, _ = batch.lifetime_rows(2)[0]
    with pytest.raises(ValueError, match="basis_index"):
        batch.h1_coordinate(0, row)
    a, b = [batch.h1_coordinate(0, row, basis_index=i) for i in (0, 1)]
    assert a.component_roots == b.component_roots == [0] * 4 + [4] * 4
    assert a.class_id != b.class_id
    assert a.phase != b.phase
    assert a.class_id == batch.h1_witness(0, row, basis_index=0).class_id
    assert a.phase == batch.h1_coordinate(0, row, basis_index=0, artifact=a.artifact).phase
    with pytest.raises(ValueError, match="basis"):
        batch.h1_coordinate(0, row, basis_index=1, artifact=a.artifact)


def test_an_automatic_lift_never_changes_the_diagram_field():
    batch = holos_tda.rips_points_batch([_square()], keep_source=True)
    row = batch.lifetime_rows(1)[0, 0]
    with pytest.raises(ValueError, match="integral_lift"):
        batch.h1_coordinate(0, row)
    with pytest.raises(ValueError, match="coordinate"):
        batch.h1_coordinate(0, row, artifact=batch.h1_witness(0, row).artifact)
    with pytest.raises(TypeError, match="integer"):
        batch.h1_coordinate(0, row, integral_lift=[(2, 3, np.timedelta64(1, "ns"))])
    proof = batch.h1_coordinate(0, row, integral_lift=[(2, 3, 1)])
    assert proof.phase == [0, 0.25, 0.5, 0.75]
    assert proof.modulus == 2
    assert proof.integral == [(2, 3, 1)]
    assert batch.h1_coordinate(0, row, artifact=proof.artifact).phase == proof.phase
    with pytest.raises(ValueError, match="already contains"):
        batch.h1_coordinate(0, row, integral_lift=proof.integral, artifact=proof.artifact)


@pytest.mark.parametrize(
    "produce",
    [holos_tda.persistent_class_sparse, holos_tda.persistent_circular_sparse],
)
def test_restricted_cochain_factor_uses_the_checked_class(produce):
    edges = [(i, (i + 1) % 4, 1.0) for i in range(4)]
    artifact = produce(4, edges, modulus=47)["artifact"]
    proof = holos_tda.verify_persistent_class(artifact, sparse=(4, edges))
    proof.cocycle.clear()
    proof.cycle.clear()
    query = proof.restricted_cochain_factor
    rows = (iter((v, u, 47 * 2**100 - k)) for u, v, k in proof.cocycle)
    assert query(rows, scale=1, modulus=47) == 1
    assert query(proof.cocycle * 2, scale=proof.scale, modulus=47) == 2
    assert query([(1, 3, 1)], scale=1, modulus=47) == 0


def test_restricted_cochain_factor_rejects_invalid_queries():
    artifact = holos_tda.persistent_class_points(_square(), modulus=47)["artifact"]
    query = holos_tda.verify_persistent_class(artifact).restricted_cochain_factor
    with pytest.raises(TypeError):
        query([], 1.0, 47)
    for prime in (47.0, "47", 2, True):
        with pytest.raises(ValueError, match="modulus"):
            query([], scale=1.0, modulus=prime)
    for scale in (True, "1", 0.99, float("nan")):
        with pytest.raises(ValueError, match="scale"):
            query([], scale=scale, modulus=47)
    for row in [(True, 0, 1), (0, 1, 1.0), (-1, 2, 0), (2**100, 1, 0), (2, 2, 0)]:
        with pytest.raises((TypeError, ValueError)):
            query([row], scale=1, modulus=47)


def test_restricted_cochain_factor_accepts_integer_arrays():
    points = _square()
    artifact = holos_tda.persistent_class_points(points, modulus=47)["artifact"]
    proof = holos_tda.verify_persistent_class(artifact)
    query = proof.restricted_cochain_factor
    terms = np.array([(v, u, k) for u, v, k in proof.cocycle], dtype=np.int64)
    assert query(terms, scale=np.float32(1), modulus=np.int64(47)) == 46
    invalid = [
        np.empty((0, 2), dtype=int),
        terms.astype(float),
        terms.astype(bool),
        np.ma.array(terms, mask=True),
        [np.ma.array(terms[0], mask=True)],
        [(0, np.bool_(True), 1)],
        [(0, 1, np.timedelta64(1, "s"))],
    ]
    for rows in invalid:
        with pytest.raises((TypeError, ValueError)):
            query(rows, scale=1, modulus=47)
