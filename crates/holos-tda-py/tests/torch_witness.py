"""Check H1 witnesses against the inputs saved by a differentiable forward pass."""

from math import copysign, inf, nextafter, sqrt

import pytest
import torch

import holos_tda
import holos_tda.torch as ht


def test_tensor_indices_from_the_full_diagram_select_the_checked_class():
    x = torch.tensor([[[0., 0.], [4., 0.], [4., 3.], [0., 3.5]]])
    batch = ht.rips_points_batch(x, modulus=47, keep_source=True)
    sample = torch.tensor(0, dtype=torch.int32)
    diagram = batch[sample]
    row = torch.where(diagram.bars[:, 0] == 1)[0][0]
    witness = batch.h1_witness(sample, row, basis_index=sample)
    assert witness.interval == tuple(diagram.bars[row, 1:].tolist())
    assert batch.h1_coordinate(sample, row).class_id == witness.class_id
    for invalid in (row[None], row.float(), row.bool()):
        for query in (diagram.h1_interval, diagram.h1_witness, diagram.h1_coordinate):
            with pytest.raises(IndexError, match="row must be a nonnegative index"):
                query(invalid)
        with pytest.raises(TypeError):
            batch[invalid]


def test_h1_interval_groups_duplicate_rows_in_torch_batches_without_source():
    points = torch.tensor(
        [
            [0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0],
            [10.0, 0.0], [11.0, 0.0], [11.0, 1.0], [10.0, 1.0],
        ],
        dtype=torch.float64,
    )
    batch = ht.rips_points_batch(
        torch.stack((points, points)), max_dim=1, threshold=2.0, ties="ordered"
    )
    diagram = batch[-1]
    rows = torch.where(diagram.bars[:, 0] == 1)[0]
    assert rows.numel() == 2

    first = batch.h1_interval(torch.tensor(-1), rows[0])
    second = diagram.h1_interval(rows[1])

    assert first == second == holos_tda.H1Interval(0, 1.0, sqrt(2.0), 2)
    assert first.basis_indices == range(2)


def test_torch_h1_queries_keep_invalid_row_and_source_errors():
    points = torch.tensor(
        [[0.0, 0.0], [4.0, 0.0], [4.0, 3.0], [0.0, 3.5]],
        dtype=torch.float64,
    )
    batch = ht.rips_points_batch(points.unsqueeze(0), modulus=47, keep_source=True)
    diagram = batch[0]
    for invalid in (
        torch.tensor(-1), torch.tensor(True), torch.tensor(0.5),
        torch.tensor(len(diagram.bars)),
    ):
        for query in (diagram.h1_interval, diagram.h1_witness, diagram.h1_coordinate):
            with pytest.raises(IndexError, match="row must be a nonnegative index"):
                query(invalid)

    h0_row = torch.where(diagram.bars[:, 0] == 0)[0][0]
    for query in (diagram.h1_witness, diagram.h1_coordinate):
        with pytest.raises(ValueError, match="selected row must be an H1 interval"):
            query(h0_row)

    without_source = ht.rips_points_batch(points.unsqueeze(0), modulus=47)[0]
    h1_row = torch.where(without_source.bars[:, 0] == 1)[0][0]
    assert without_source.h1_interval(h1_row).multiplicity == 1
    for query in (without_source.h1_witness, without_source.h1_coordinate):
        with pytest.raises(
            ValueError, match="checking an H1 row requires keep_source=True"
        ):
            query(h1_row)


def test_ordered_death_edge_can_lie_outside_the_checked_triangle():
    # Two triangles through vertices 4 and 5 fill the loop along diagonal
    # (0, 2) in triangle order. Edge order admits (1, 3) first.
    index = torch.tensor([
        [0, 1, 2, 0, 0, 1, 2, 0, 3, 2, 0, 1],
        [1, 2, 3, 3, 4, 4, 4, 5, 5, 5, 2, 3],
    ])
    weights = torch.tensor([1.0] * 10 + [2.0, 2.0], requires_grad=True)
    diagram = ht.rips_sparse(6, index, weights, ties="ordered", keep_source=True)
    row = 6
    proof = diagram.h1_witness(row)
    assert proof.interval == (1.0, 2.0)
    assert proof.multiplicity == 1
    assert not {1, 3}.issubset(proof.death_triangle)
    assert {0, 2}.issubset(proof.death_triangle)
    assert diagram.edges[row, 1].tolist() == [1, 3]
    diagram.bars[row, 2].backward()
    assert weights.grad.tolist() == [0.0] * 11 + [1.0]
    for delta in [-0.125, 0.125]:
        changed = weights.detach().clone()
        changed[-1] += delta
        other = ht.rips_sparse(6, index, changed, ties="ordered")
        assert other.bars[row, 2].item() == min(2, 2 + delta)


def test_batch_witness_uses_local_rows_and_pre_update_coordinates():
    points = torch.tensor([[0, 0], [4, 0], [4, 3], [0, 3.5]], dtype=torch.float64)
    clouds = torch.stack([points, 2 * points]).requires_grad_()
    batch = ht.rips_points_batch(clouds, max_dim=2, modulus=3, keep_source=True)
    batch.lifetimes(2).sum().backward()
    with torch.no_grad():
        clouds.zero_()
    rows = batch.lifetime_rows(2)
    assert rows.tolist() == [[4, -1], [4, -1]]
    row, padding = rows[1]
    with pytest.raises((IndexError, ValueError)):
        batch.h1_witness(1, padding)
    proof = batch.h1_witness(1, row)
    assert proof.interval == (sqrt(65), 10.0)
    assert proof.modulus == 3
    assert batch[1].h1_witness(row).artifact == proof.artifact
    single = ht.rips_points(2 * points, modulus=3, keep_source=True)
    assert single.h1_witness(row, artifact=proof.artifact).birth_edge == (2, 3)
    with pytest.raises(ValueError):
        batch.h1_witness(0, row, artifact=proof.artifact)


def test_sparse_witness_checks_isolates_excluded_edges_field_and_cutoff():
    index = torch.tensor([[0, 1, 2, 3, 0], [1, 2, 3, 0, 2]])
    weights = torch.arange(1, 6, dtype=torch.float64, requires_grad=True)
    diagram = ht.rips_sparse(5, index, weights, threshold=4.5, keep_source=True)
    assert diagram.edge_rows[5].tolist() == [3, -1]
    other_index = index.flip((0, 1))
    other_weights = weights.detach().flip(0)
    with torch.no_grad():
        weights.mul_(2)
        index.zero_()
    proof = diagram.h1_witness(5)
    assert proof.interval == (4.0, inf)
    assert proof.threshold == 4.5
    assert (proof.death_triangle, proof.bounding_chain) == (None, [])

    def replay(n=5, modulus=2, threshold=4.5):
        other = ht.rips_sparse(
            n, other_index, other_weights, threshold=threshold,
            modulus=modulus, keep_source=True,
        )
        assert other.bars[n].tolist() == [1, 4, inf]
        return other

    reordered = replay()
    assert reordered.edge_rows[5].tolist() == [1, -1]
    assert reordered.h1_witness(5, artifact=proof.artifact).birth_edge == (0, 3)
    variants = [(replay(n=4), 4), (replay(modulus=3), 5), (replay(threshold=4.75), 5)]
    other_weights[0] = nextafter(5.0, inf)
    for changed, row in [*variants, (replay(), 5)]:
        with pytest.raises(ValueError):
            changed.h1_witness(row, artifact=proof.artifact)


def test_repeated_rows_select_an_interval_and_require_a_basis_index():
    index = torch.tensor([[0, 0, 0, 1, 1, 1, 0], [2, 3, 4, 2, 3, 4, 1]])
    weights = torch.tensor([1.0] * 6 + [2.0])
    diagram = ht.rips_sparse(5, index, weights, keep_source=True, ties="ordered")
    assert diagram.finite().tolist() == [[1, 2], [1, 2]]
    with pytest.raises(ValueError):
        diagram.h1_witness(5)
    proof = diagram.h1_witness(5, basis_index=1)
    assert proof.multiplicity == 2 and proof.basis_index == 1
    assert diagram.h1_witness(6, basis_index=1).artifact == proof.artifact
    with pytest.raises(ValueError):
        diagram.h1_witness(6, basis_index=0, artifact=proof.artifact)


def test_sparse_default_explicit_infinity_and_zero_have_distinct_proofs():
    index = torch.tensor([[0, 1, 2, 3], [1, 2, 3, 0]])
    weights = torch.zeros(4)

    def compute(threshold):
        return ht.rips_sparse(
            4, index, weights, threshold=threshold, ties="ordered", keep_source=True
        )

    # Zero-length H0 bars are absent, so only one H0 bar precedes the loop.
    full = compute(None).h1_witness(1)
    assert full.threshold is None
    explicit = compute(inf)
    assert explicit.h1_witness(1).threshold == inf
    with pytest.raises(ValueError, match="threshold"):
        explicit.h1_witness(1, artifact=full.artifact)
    zero = compute(-0.0).h1_witness(1)
    assert zero.threshold == 0.0 and copysign(1.0, zero.threshold) == 1.0


def test_unique_endpoints_agree_with_the_checked_pair():
    points = torch.tensor([[0, 0], [4, 0], [4, 3], [0, 3.5]], dtype=torch.float64)
    diagram = ht.rips_points(points, keep_source=True)
    proof = diagram.h1_witness(4)
    birth, death = diagram.edges[4].tolist()
    assert tuple(birth) == proof.birth_edge
    assert set(death).issubset(proof.death_triangle)
    assert proof.multiplicity == 1


def test_zero_sign_does_not_change_the_class_id():
    index = torch.tensor([[0, 1, 2, 3], [1, 2, 3, 0]])
    weights = torch.zeros(4)

    def solve(x):
        return ht.rips_sparse(4, index, x, keep_source=True, ties="ordered")

    proof = solve(weights).h1_witness(1)
    negative = solve(-weights)
    assert negative.h1_witness(1).class_id == proof.class_id
    assert negative.h1_witness(1, artifact=proof.artifact).interval == proof.interval


def test_check_phases_after_a_point_update():
    points = torch.tensor([[0, 0], [4, 0], [4, 3], [0, 3.5]], dtype=torch.float64)
    inputs = torch.stack([points, points * 2]).requires_grad_()
    batch = ht.rips_points_batch(inputs, modulus=47, keep_source=True)
    row = batch.lifetime_rows(1)[1, 0]
    batch.lifetimes(1).sum().backward()
    with torch.no_grad():
        inputs.add_(inputs.grad)
    proof = batch.h1_coordinate(1, row)
    assert len(proof.phase) == 4
    assert proof.phase[0] == 0.0
    assert batch[1].h1_coordinate(row, artifact=proof.artifact).phase == proof.phase
    before = ht.rips_points(2 * points, modulus=47, keep_source=True)
    assert before.h1_coordinate(row, artifact=proof.artifact).class_id == proof.class_id
    after = ht.rips_points(inputs[1], modulus=47, keep_source=True, ties="ordered")
    with pytest.raises(ValueError):
        after.h1_coordinate(row, artifact=proof.artifact)
