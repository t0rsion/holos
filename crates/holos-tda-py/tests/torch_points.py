"""Check Rips endpoints and their derivatives with respect to point coordinates."""

from math import inf, sqrt

import numpy as np
import pytest
import torch

import holos_tda.torch as ht
from holos_tda import rips_directional_points


POINTS = [[0, 0], [4, 0], [4, 3], [0, 3.5]]


@pytest.mark.parametrize("dtype", [torch.float32, torch.float64])
def test_each_point_accumulates_gradients_from_all_incident_edges(dtype):
    x = torch.tensor(POINTS, dtype=dtype, requires_grad=True)
    result = ht.rips_points(x)
    assert result.edge_rows is None
    assert result.edge_radius > 0
    missing = [-1, -1]
    edges = [
        [missing, [1, 2]],
        [missing, [0, 3]],
        [missing, [0, 1]],
        [missing, missing],
        [[2, 3], [0, 2]],
    ]
    torch.testing.assert_close(result.edges, torch.tensor(edges, dtype=torch.int64))
    bars = [[0, 0, d] for d in (3, 3.5, 4, inf)] + [[1, sqrt(65) / 2, 5]]
    torch.testing.assert_close(result.bars, torch.tensor(bars, dtype=torch.float64))

    # Each half squared distance contributes x[i] - x[j] at point i.
    finite = torch.cat((result.finite(dim=0), result.finite(dim=1)))
    (finite.square().sum() / 2).backward()
    expected = [[-8, -6.5], [4, -3], [8, 5.5], [-4, 4]]
    torch.testing.assert_close(x.grad, x.new_tensor(expected))


def test_finite_endpoint_and_lifetime_jacobians():
    def endpoints(x):
        batch = ht.rips_points_batch(x.unsqueeze(0), modulus=3)
        return batch[0].finite(dim=0), batch[0].finite(dim=1), batch.lifetimes(2)

    x = torch.tensor(POINTS, dtype=torch.float64, requires_grad=True)
    assert torch.autograd.gradcheck(endpoints, (x,))
    assert torch.autograd.gradgradcheck(endpoints, (x,))


def test_repeated_view_accumulates_gradients_before_returning_them_to_the_model():
    x = torch.nn.Parameter(torch.tensor(POINTS, dtype=torch.float32))
    batch = ht.rips_points_batch(x.expand(3, -1, -1))
    assert not np.shares_memory(batch.bars.detach().numpy(), batch.native.bars)
    loss = batch.lifetimes(2).to(x).sum()
    loss.backward()
    expected = torch.autograd.grad(ht.rips_points(x).finite().diff(dim=1).sum(), x)[0]
    torch.testing.assert_close(x.grad, 3 * expected)
    with torch.inference_mode():
        fixed = ht.rips_points_batch(x.expand(3, -1, -1))
        torch.testing.assert_close(fixed.bars, batch.bars)
        assert not fixed.bars.requires_grad


def test_threshold_survivor_only_differentiates_the_birth():
    x = torch.tensor(POINTS, dtype=torch.float64, requires_grad=True)
    result = ht.rips_points(x, threshold=4.5)
    assert result.edges[-1].tolist() == [[2, 3], [-1, -1]]
    assert result.finite(dim=1).shape == (0, 2)
    births = result.surviving_births(dim=1)
    torch.testing.assert_close(births, x.new_tensor([sqrt(65) / 2]))
    births.sum().backward()
    expected = x.new_tensor([[0, 0], [0, 0], [8, -1], [-8, 1]]) / sqrt(65)
    torch.testing.assert_close(x.grad, expected)


def test_ordered_square_differentiates_the_selected_edges():
    square = [[0, 0], [1, 0], [1, 1], [0, 1]]
    x = torch.tensor(square, dtype=torch.float64, requires_grad=True)
    with pytest.raises(ValueError):
        ht.rips_points(x)
    result = ht.rips_points(x, ties="ordered")
    assert result.edge_radius == 0
    assert result.edges[-1].tolist() == [[0, 1], [1, 3]]
    (result.finite(dim=1).square().sum() / 2).backward()
    expected = [[-1, 0], [2, -1], [0, 0], [-1, 1]]
    torch.testing.assert_close(x.grad, x.new_tensor(expected))


def test_strided_batch_matches_independent_losses_and_gradients():
    p = torch.tensor(POINTS, dtype=torch.float64)
    x = torch.stack([p, 1.375 * p.roll(1, 0), 0.75 * p.flip(0)], dim=1)
    x = x.transpose(0, 1).requires_grad_()
    assert not x.is_contiguous()
    batch = ht.rips_points_batch(x, threshold=5.25, n_jobs=2)
    y = x.detach().contiguous().requires_grad_()
    singles = [ht.rips_points(cloud, threshold=5.25) for cloud in y]
    assert len(batch) == len(singles)
    torch.testing.assert_close(batch.bars, torch.cat([s.bars for s in singles]))
    for i, single in enumerate(singles):
        torch.testing.assert_close(batch[i].edges, single.edges)
        torch.testing.assert_close(batch[i].bars, single.bars)

    h1 = batch.lifetimes(2, dim=1)
    h0 = batch.lifetimes(2, dim=0)
    loops = torch.stack([s.finite(dim=1).diff(dim=1).sum() for s in singles])
    joins = torch.stack([s.finite(dim=0)[-2:, 1].flip(0) for s in singles])
    torch.testing.assert_close(h1, torch.stack([loops, torch.zeros_like(loops)], dim=1))
    torch.testing.assert_close(h0, joins)
    (h1.square().sum() + h0.sum()).backward()
    (loops.square().sum() + joins.sum()).backward()
    torch.testing.assert_close(x.grad, y.grad)


@pytest.mark.parametrize("n", [0, 1])
def test_no_edges_give_zero_gradients(n):
    x = torch.zeros(n, 2, dtype=torch.float64, requires_grad=True)
    result = ht.rips_points(x)
    assert result.bars.shape == (n, 3)
    assert result.edges.shape == (n, 2, 2)
    assert result.finite(dim=1).shape == (0, 2)
    result.finite(dim=1).sum().backward()
    torch.testing.assert_close(x.grad, torch.zeros_like(x))


@pytest.mark.parametrize("size, n", [(0, 4), (2, 0)])
def test_empty_batch_axes_keep_zero_gradients(size, n):
    x = torch.empty(size, n, 2, dtype=torch.float64, requires_grad=True)
    batch = ht.rips_points_batch(x)
    assert len(batch) == size
    assert batch.bars.shape == (0, 3)
    loss_terms = batch.lifetimes(2, dim=1)
    torch.testing.assert_close(loss_terms, x.new_zeros((size, 2)))
    loss_terms.sum().backward()
    torch.testing.assert_close(x.grad, torch.zeros_like(x))


@pytest.mark.parametrize("device", ["cpu", "cuda"])
def test_saved_batch_gradients_keep_float64_distances(device):
    if device == "cuda" and not torch.cuda.is_available():
        pytest.skip("CUDA is unavailable")
    # The two shortest distances in cloud 0 both round to 1 in float32.
    x = torch.tensor(
        [[[0, 0], [1, 0], [2, 2**-12]], [[0, 0], [3, 4], [3, 6]]],
        dtype=torch.float32, device=device, requires_grad=True,
    )
    with torch.autograd.graph.save_on_cpu():
        batch = ht.rips_points_batch(x, max_dim=0)
        lengths = batch.lifetimes(1, dim=0)
    assert batch.lifetime_rows(1, dim=0).tolist() == [[1], [1]]
    assert batch[1].edges[1, 1].tolist() == [0, 1]
    points = x.double()
    expected = torch.linalg.vector_norm(
        torch.stack([points[0, 2] - points[0, 1], points[1, 1] - points[1, 0]]),
        dim=1, keepdim=True,
    )
    torch.testing.assert_close(lengths, expected, rtol=1e-14, atol=0)

    def derivatives(values):
        first, = torch.autograd.grad(values.sum(), x, create_graph=True)
        second, = torch.autograd.grad(first[:, 1, 1].sum(), x)
        return first, second

    torch.testing.assert_close(derivatives(lengths), derivatives(expected))


def test_tied_lifetimes_send_the_gradient_to_the_first_loop():
    # The rectangles have H1 intervals [4, 5) and [12, 13).
    p = torch.tensor(
        [[0, 0], [4, 0], [4, 3], [0, 3], [30, 0], [42, 0], [42, 5], [30, 5]],
        dtype=torch.float64,
    )
    x = torch.stack([torch.zeros_like(p), p]).requires_grad_()
    batch = ht.rips_points_batch(x, threshold=14, ties="ordered")
    longest = batch.lifetimes(1)
    assert longest.tolist() == [[0.0], [1.0]]
    assert batch.lifetime_rows(1).tolist() == [[-1], [8]]
    longest.sum().backward()
    loop = x[1]
    length = (loop[3] - loop[1]).norm() - (loop[1] - loop[0]).norm()
    torch.testing.assert_close(x.grad, torch.autograd.grad(length, x)[0])


def test_right_derivative_matches_the_gradient_inside_the_radius():
    x = torch.tensor(POINTS, dtype=torch.float64, requires_grad=True)
    v = x.new_tensor([[0, 1], [1, -1], [-1, 0], [0, -1]])
    birth, death = ht.rips_points(x).finite(dim=1)[0]
    (death - birth).backward()
    row = rips_directional_points(POINTS, v.tolist(), check_through=0.001)[-1]
    assert row.dim == 1 and row.opening_order == 0
    assert (v * x.grad).sum().item() == pytest.approx(row.death_velocity - row.birth_velocity)


def test_motion_can_open_a_loop_missing_from_the_ordered_gradient():
    tetra = [(1, 1, 1), (1, -1, -1), (-1, -1, 1), (-1, 1, -1)]
    x = torch.tensor(tetra, dtype=torch.float64, requires_grad=True)
    assert ht.rips_points(x, ties="ordered").finite(dim=1).shape == (0, 2)
    v = [(0, 0, -z) for _, _, z in tetra]
    loop = rips_directional_points(tetra, v)[-1]
    assert loop.dim == 1 and loop.opening_order == 1
    assert loop.death_velocity - loop.birth_velocity == sqrt(2)


def test_square_lifetime_decreases_along_its_ordered_gradient():
    square = [[0, 0], [1, 0], [1, 1], [0, 1]]
    x = torch.tensor(square, dtype=torch.float64, requires_grad=True)
    birth, death = ht.rips_points(x, ties="ordered").finite(dim=1)[0]
    (g,) = torch.autograd.grad(death - birth, x)
    assert g.square().sum().item() == pytest.approx(4 - sqrt(2), rel=1e-14)

    # The longest side sets birth and the shorter diagonal sets death.
    rows = rips_directional_points(square, g.tolist())
    (loop,) = (row for row in rows if row.dim == 1)
    assert loop.opening_order == 0
    assert loop.birth_velocity == pytest.approx(1 / sqrt(2), rel=1e-14)
    assert loop.death_velocity == pytest.approx(-1 / sqrt(2), rel=1e-14)


@pytest.mark.parametrize("shift, expected", [(0, -4 / 5), (1, 4 / 5)])
def test_ordered_shear_gradient_depends_on_vertex_labels(shift, expected):
    x = torch.tensor([[0, 0], [4, 0], [4, 3], [0, 3]], dtype=torch.float64)
    v = x.new_tensor([[0, 0], [0, 0], [1, 0], [1, 0]])
    t = x.new_zeros((), requires_grad=True)
    points = (x + t * v).roll(shift, 0)
    birth, death = ht.rips_points(points, ties="ordered").finite(dim=1)[0]
    (slope,) = torch.autograd.grad(death - birth, t)
    assert slope.item() == pytest.approx(expected, rel=1e-14)

    # Both horizontal sides stay fixed. The first diagonal to enter shortens.
    rows = rips_directional_points(points.detach().tolist(), v.roll(shift, 0).tolist())
    (loop,) = (row for row in rows if row.dim == 1)
    assert loop.opening_order == 0
    assert loop.birth_velocity == 0
    assert loop.death_velocity == -4 / 5
