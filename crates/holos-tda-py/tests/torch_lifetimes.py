"""Check lifetime selection on a point cloud, a batch slice, and a sparse graph."""

import numpy as np
import pytest
import torch

import holos_tda.torch as ht


@pytest.mark.parametrize("device", ["cpu", "cuda"])
def test_single_and_slice_use_local_rows_and_preserve_the_point_gradient(device):
    if device == "cuda" and not torch.cuda.is_available():
        pytest.skip("CUDA is unavailable")
    x = torch.tensor(
        [[0., 0.], [4., 0.], [4., 3.], [0., 3.5]], device=device, requires_grad=True
    )
    batch = ht.rips_points_batch(torch.stack([2 * x, x]), keep_source=True)
    single = ht.rips_points(x, keep_source=True)
    for diagram in (single, batch[-1]):
        rows = diagram.lifetime_rows(np.int64(2))
        assert isinstance(rows, np.ndarray) and rows.dtype == np.int64
        assert rows.tolist() == [4, -1]
        assert diagram.h1_witness(rows[0]).interval == tuple(diagram.bars[4, 1:].tolist())
        assert diagram.lifetime_rows(4, dim=0).tolist() == [2, 1, 0, -1]
        torch.testing.assert_close(diagram.lifetimes(4, dim=0), batch.lifetimes(4, dim=0)[1])
    expected = batch.lifetimes(2)[1]
    actual = single.lifetimes(2)
    torch.testing.assert_close(actual, expected)
    torch.testing.assert_close(
        torch.autograd.grad(actual.sum(), x), torch.autograd.grad(expected.sum(), x)
    )


def test_sparse_tied_lifetimes_differentiate_the_first_diagram_row():
    index = torch.tensor([[0, 0, 0, 1, 1, 1, 3, 2], [2, 3, 4, 2, 3, 4, 4, 4]])
    weights = torch.tensor([1.0, 2, 3, 4, 5, 5, 7, 7], requires_grad=True)
    diagram = ht.rips_sparse(5, index, weights, ties="ordered")
    assert diagram.lifetime_rows(3).tolist() == [5, 6, -1]
    assert diagram.lifetimes(3).tolist() == [2, 2, 0]
    assert diagram.lifetime_rows(1).tolist() == [5]
    diagram.lifetimes(1).sum().backward()
    assert weights.grad.tolist() == [0, 0, 0, 0, 0, -1, 0, 1]

    weights.grad = None
    cut = ht.rips_sparse(5, index, weights, ties="ordered", threshold=6)
    assert cut.surviving_births().tolist() == [5, 5]
    assert cut.lifetime_rows(2).tolist() == [-1, -1]
    lengths = cut.lifetimes(2)
    torch.testing.assert_close(lengths, cut.bars.new_zeros(2))
    lengths.sum().backward()
    torch.testing.assert_close(weights.grad, torch.zeros_like(weights))


def test_longest_loop_can_change_inside_the_edge_radius():
    # The chords (2, 3) and (2, 4) close the intervals [5, 7) and [6, 8).
    index = torch.tensor([[0, 0, 0, 1, 1, 1, 2, 2], [2, 3, 4, 2, 3, 4, 3, 4]])
    weights = torch.arange(1, 9, dtype=torch.float64, requires_grad=True)
    step = torch.zeros_like(weights)
    step[-1] = 0.125
    before = ht.rips_sparse(5, index, weights - step)
    tied = ht.rips_sparse(5, index, weights)
    after = ht.rips_sparse(5, index, weights + step)
    assert 2 * step[-1].item() < before.edge_radius
    assert torch.equal(before.edge_rows, after.edge_rows)
    assert before.lifetime_rows(1).tolist() == [5]
    assert tied.lifetimes(2).tolist() == [2, 2]
    assert tied.lifetime_rows(1).tolist() == [5]
    assert after.lifetime_rows(1).tolist() == [6]
    tied.lifetimes(1).sum().backward()
    assert weights.grad.tolist() == [0, 0, 0, 0, -1, 0, 1, 0]


def test_zero_weight_edges_can_put_the_first_loop_before_row_n():
    index = torch.tensor([[0, 1, 2, 3, 0], [1, 2, 3, 0, 2]])
    weights = torch.tensor([0.0, 0, 0, 0, 1])
    diagram = ht.rips_sparse(4, index, weights, ties="ordered", keep_source=True)
    row, padding = diagram.lifetime_rows(2)
    assert (row, padding) == (1, -1)
    assert diagram.h1_witness(row).interval == (0, 1)
    with pytest.raises(IndexError):
        diagram.h1_witness(padding)


def test_empty_diagrams_validate_options_and_return_connected_zeros():
    points = torch.empty((0, 2), requires_grad=True)
    weights = torch.empty(0, requires_grad=True)
    sparse = ht.rips_sparse(0, torch.empty((2, 0), dtype=torch.long), weights)
    for diagram, source in [(ht.rips_points(points), points), (sparse, weights)]:
        assert diagram.lifetime_rows(2).tolist() == [-1, -1]
        loss = diagram.lifetimes(2)
        torch.testing.assert_close(loss, diagram.bars.new_zeros(2))
        loss.sum().backward()
        torch.testing.assert_close(source.grad, torch.zeros_like(source))
        for method in (diagram.lifetime_rows, diagram.lifetimes):
            with pytest.raises(ValueError, match="k must"):
                method(True)
            with pytest.raises(ValueError, match="dim must"):
                method(1, dim=2)


def test_longest_sparse_loop_uses_the_full_diagram_index():
    # In this bipartite graph, adding four chords kills 16 loops.
    edges = [(i, j) for i in range(5) for j in range(5, 10)]
    edges.extend((0, i) for i in range(1, 5))
    weights = torch.tensor([*range(1, 26), 27, 30, 32, 50.], requires_grad=True)
    diagram = ht.rips_sparse(10, torch.tensor(edges).T, weights, keep_source=True)
    filtered = diagram.finite().diff().argmax()
    assert diagram.h1_witness(filtered).interval == (9, 27)
    row, = diagram.lifetime_rows(1)
    assert row == 22 and diagram.h1_witness(row).interval == (22, 50)
    diagram.lifetimes(1).sum().backward()
    assert weights.grad.tolist() == [0] * 21 + [-1] + [0] * 6 + [1]
