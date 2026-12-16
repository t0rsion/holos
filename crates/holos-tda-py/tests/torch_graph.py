"""Tests for persistence gradients with respect to sparse edge weights."""

from itertools import combinations
from random import Random

import pytest
import torch

import holos_tda.torch as ht
from rips_oracle import oracle


def _check_graph(n, rows, dtype, **options):
    expected = oracle(n, rows, **options)
    u, v, values = zip(*rows)
    weights = torch.tensor(values, dtype=dtype, requires_grad=True)
    result = ht.rips_sparse(n, torch.tensor([u, v]), weights, **options)
    assert result.edge_radius > 0
    assert result.bars.dtype == torch.float64
    assert result.edge_rows.dtype == result.edges.dtype == torch.int64
    assert result.bars.tolist() == [list(bar[:3]) for bar in expected]

    # Give every output a distinct derivative, including constant endpoints.
    seed = torch.arange(1, result.bars.numel() + 1, dtype=torch.float64)
    seed = seed.reshape_as(result.bars)
    gradient = _expected_gradient(rows, expected, result, seed)
    result.bars.backward(seed)
    assert weights.grad.dtype == dtype
    assert weights.grad.tolist() == gradient
    return result


def _expected_gradient(rows, expected, result, seed):
    gradient = [0] * len(rows)
    for i, bar in enumerate(expected):
        for j, row in enumerate((bar.birth_edge, bar.death_edge)):
            if row is None:
                assert result.edge_rows[i, j] == -1
                assert result.edges[i, j].tolist() == [-1, -1]
            else:
                assert result.edge_rows[i, j] == row
                assert result.edges[i, j].tolist() == sorted(rows[row][:2])
                gradient[row] += seed[i, j + 1].item()
    return gradient


@pytest.mark.parametrize("dtype", [torch.float32, torch.float64])
def test_random_graphs_match_boundary_reduction(dtype):
    rng = Random(1047)
    for i in range(24):
        n = rng.randrange(4, 9)
        pairs = list(combinations(range(n), 2))
        rng.shuffle(pairs)
        count = rng.randint(n, len(pairs))
        rows = [(u, v, k + 1) for k, (u, v) in enumerate(pairs[:count])]
        rng.shuffle(rows)
        threshold = rng.randrange(1, count) + 0.5 if i % 2 else None
        modulus = rng.choice([2, 3])
        _check_graph(n, rows, dtype, max_dim=i % 3, modulus=modulus, threshold=threshold)


def test_octahedron_has_a_finite_h2_interval():
    pairs = [(u, v) for u, v in combinations(range(6), 2) if u // 2 != v // 2]
    rows = [(v, u, k + 1) for k, (u, v) in enumerate(pairs)]
    rows.insert(1, (1, 0, 13))
    result = _check_graph(6, rows, torch.float64, max_dim=2, modulus=3)
    assert result.finite(dim=2).tolist() == [[12, 13]]


def test_one_edge_fills_both_loops_of_a_complete_bipartite_graph():
    index = torch.tensor([[1, 0, 0, 0, 1, 1, 1], [0, 2, 3, 4, 2, 3, 4]])
    weights = torch.tensor([7.0, 1, 2, 3, 4, 5, 6], requires_grad=True)
    result = ht.rips_sparse(5, index, weights)
    finite = result.finite(dim=1)
    assert finite.tolist() == [[5, 7], [6, 7]]
    losses = finite[:, 1] - finite[:, 0]
    (2 * losses[0] + 3 * losses[1]).backward()
    assert weights.grad.tolist() == [5, 0, 0, 0, 0, -2, -3]

    weights.grad = None
    cut = ht.rips_sparse(5, index, weights, threshold=6.75)
    assert 0 < cut.edge_radius <= 0.25
    assert cut.finite(dim=1).shape == (0, 2)
    births = cut.surviving_births(dim=1)
    assert births.tolist() == [5, 6]
    births.sum().backward()
    assert weights.grad.tolist() == [0, 0, 0, 0, 0, 1, 1]


@pytest.mark.parametrize("order", [[0, 1, 2, 3, 4, 5], [5, 0, 3, 4, 2, 1]])
def test_ordered_ties_follow_vertex_labels_after_a_shuffle(order):
    index = torch.tensor([[1, 1, 2, 3, 0, 3], [0, 2, 3, 0, 2, 1]])
    weights = torch.tensor([1.0, 1, 1, 1, 2, 2], requires_grad=True)
    result = ht.rips_sparse(4, index[:, order], weights[order], ties="ordered", n_jobs=2)
    assert result.edge_radius == 0
    assert result.edges[-1].tolist() == [[0, 1], [1, 3]]
    assert result.edge_rows[-1].tolist() == [order.index(0), order.index(5)]
    loop = result.finite(dim=1)
    assert loop.tolist() == [[1, 2]]
    (loop[0, 1] - loop[0, 0]).backward()
    assert weights.grad.tolist() == [-1, 0, 0, 0, 0, 1]


def test_a_zero_weight_cycle_preserves_canonical_birth_and_edge_gradient():
    index = torch.tensor([[0, 1], [1, 2], [2, 3], [3, 0], [2, 0]], dtype=torch.int32).T
    raw = torch.tensor([-0.0, 9, 0, 9, 0, 9, 0, 9, 1, 9], requires_grad=True)
    weights = raw[::2]
    with torch.no_grad():
        constant = ht.rips_sparse(4, index, weights, ties="ordered")
        assert not constant.bars.requires_grad
        assert not constant.finite()[0, 0].signbit()
    result = ht.rips_sparse(4, index, weights, ties="ordered")
    assert not result.finite()[0, 0].signbit()
    assert result.edge_rows[-1].tolist() == [0, 4]
    result.finite().diff(dim=1).sum().backward()
    assert raw.grad.tolist() == [-1, 0, 0, 0, 0, 0, 0, 0, 1, 0]


def test_identical_ordered_bars_keep_their_birth_order_and_gradients():
    index = torch.tensor([[0, 0, 0, 1, 1, 1, 3, 2], [2, 3, 4, 2, 3, 4, 4, 4]])
    weights = torch.tensor([1.0, 2, 3, 4, 5, 5, 7, 7], requires_grad=True)
    with pytest.raises(ValueError, match="graph has zero edge radius"):
        ht.rips_sparse(5, index, weights)
    result = ht.rips_sparse(5, index, weights, ties="ordered")
    # Edge (1, 4) creates the first loop. Edge (3, 4) kills the second loop first.
    assert result.edge_rows[-2:].tolist() == [[5, 7], [4, 6]]
    pairs = result.finite()
    assert pairs.tolist() == [[5, 7], [5, 7]]
    pairs.backward(pairs.new_tensor([[-2, 3], [-5, 7]]))
    assert weights.grad.tolist() == [0, 0, 0, 0, -5, -2, 7, 3]
