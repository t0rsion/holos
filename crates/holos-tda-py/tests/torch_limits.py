"""Numerical limits and invalid inputs for the PyTorch adapter."""

import math
import sys

import pytest
import torch

import holos_tda.torch as ht


@pytest.mark.parametrize(
    "distance, seed", [(1e308, 10.0), (1e-320, 1e-10), (math.ulp(0.0), 1.0)]
)
def test_extreme_distances_preserve_the_native_value_and_gradient(distance, seed):
    x = torch.tensor([[0.0, 0.0], [distance, 0.0]], dtype=torch.float64, requires_grad=True)
    death = ht.rips_points(x, max_dim=0).finite(dim=0)[0, 1]
    assert death.item() == distance
    death.backward(x.new_tensor(seed))
    assert x.grad.tolist() == [[-seed, 0.0], [seed, 0.0]]


def test_coordinate_subtraction_widens_before_it_can_overflow():
    x = torch.tensor([[-2e38], [2e38]], dtype=torch.float32, requires_grad=True)
    death = ht.rips_points(x).finite(dim=0)[0, 1]
    assert death.item() == 2 * x[1, 0].item()
    death.backward()
    assert x.grad.tolist() == [[-1.0], [1.0]]


def test_a_tiny_direction_can_give_a_unit_parameter_gradient():
    t = torch.zeros((), dtype=torch.float64, requires_grad=True)
    seed = t.new_tensor(2.0**600)
    point = torch.stack((seed, 2.0**-500 + t * 2.0**500))
    x = torch.stack((torch.zeros_like(point), point))
    death = ht.rips_points(x, max_dim=0).finite(dim=0)[0, 1]
    first, = torch.autograd.grad(death, t, grad_outputs=seed, create_graph=True)
    second, = torch.autograd.grad(first, t)
    assert first.item() == 1.0
    assert second.item() == 2.0**1000


@pytest.mark.parametrize(
    "large, small, seed, expected",
    [
        (0.75, math.ulp(0.0), -0.75 * 2.0**1023, -(2.0**-51)),
        (math.ulp(0.0), 0.0, sys.float_info.max, 0.0),
        (sys.float_info.max, sys.float_info.min, sys.float_info.max, sys.float_info.min),
    ],
)
def test_seeded_gradient_across_coordinate_scales(large, small, seed, expected):
    x = torch.tensor([[0., 0.], [large, small]], dtype=torch.float64, requires_grad=True)
    death = ht.rips_points(x, max_dim=0).finite(dim=0)[0, 1]
    death.backward(x.new_tensor(seed))
    torch.testing.assert_close(x.grad[1], x.new_tensor([seed, expected]), rtol=2e-15, atol=0)


@pytest.mark.parametrize("unit", [math.ulp(0.0), 1e-200, 1e307])
def test_gradient_uses_the_direction_even_when_squared_length_is_out_of_range(unit):
    x = torch.tensor([[0., 0.], [3 * unit, 4 * unit]], dtype=torch.float64, requires_grad=True)
    length = ht.rips_points(x, max_dim=0).lifetimes(1, dim=0)
    assert length.item() == pytest.approx(5 * unit, rel=2e-15, abs=0.0)
    length.sum().backward()
    torch.testing.assert_close(x.grad, x.new_tensor([[-0.6, -0.8], [0.6, 0.8]]))


def test_ordered_duplicates_never_select_a_zero_length_point_edge():
    x = torch.tensor(
        [[[0., 0.], [0., 0.], [0., 1.], [1., 0.], [1., 1.]],
         [[0., 0.], [1., 0.], [1., 1.], [1., 1.], [1., 1.]]],
        requires_grad=True,
    )
    batch = ht.rips_points_batch(x, max_dim=2, threshold=1, ties="ordered")
    for cloud, diagram in zip(x, batch):
        pairs = diagram.edges.reshape(-1, 2)
        u, v = pairs[pairs[:, 0] >= 0].T
        assert (cloud[u] != cloud[v]).any(dim=1).all()
    batch[0].surviving_births().sum().backward()
    assert torch.isfinite(x.grad).all()
    assert x.grad[0].count_nonzero() > 0
    assert x.grad[1].count_nonzero() == 0


def test_a_point_distance_cannot_overflow_to_an_absent_edge():
    v = sys.float_info.max
    x = torch.tensor([[v], [-v]], dtype=torch.float64)
    with pytest.raises(ValueError, match="overflow"):
        ht.rips_points(x, threshold=1.0)


def test_a_duplicate_point_does_not_receive_a_nan_gradient():
    x = torch.tensor([[0.0], [0.0], [1.0]], requires_grad=True)
    with pytest.raises(ValueError, match="zero edge radius"):
        ht.rips_points(x)
    result = ht.rips_points(x, ties="ordered")
    result.finite(dim=0).sum().backward()
    assert x.grad.tolist() == [[0.0], [-1.0], [1.0]]


def test_threshold_boundary_and_ties_are_explicit():
    x = torch.tensor([[[0.0], [2.0]], [[0.0], [1.0]]], requires_grad=True)
    with pytest.raises(ValueError, match="cloud 1"):
        ht.rips_points_batch(x, threshold=1.0)
    ordered = ht.rips_points_batch(x, threshold=1.0, ties="ordered")
    ordered.lifetimes(1, dim=0).sum().backward()
    assert x.grad.tolist() == [[[0.0], [0.0]], [[-1.0], [1.0]]]


def test_sparse_isolates_give_an_empty_gradient():
    index = torch.empty((2, 0), dtype=torch.int64)
    weights = torch.empty(0, requires_grad=True)
    result = ht.rips_sparse(3, index, weights)
    assert result.surviving_births(dim=0).shape == (3,)
    result.finite(dim=1).sum().backward()
    assert weights.grad.shape == (0,)


@pytest.mark.parametrize("value", [torch.nan, torch.inf, -1.0])
def test_sparse_weights_must_be_finite_and_nonnegative(value):
    with pytest.raises(ValueError):
        ht.rips_sparse(2, torch.tensor([[0], [1]]), torch.tensor([value]))


@pytest.mark.parametrize(
    "index, error",
    [
        (torch.tensor([[0, 1], [1, 0]]), ValueError),
        (torch.tensor([[0, 1], [1, 1]]), ValueError),
        (torch.tensor([[0, 1], [1, 3]]), ValueError),
        (torch.tensor([[0, 1], [1, -1]]), ValueError),
        (torch.tensor([[0], [1]]), ValueError),
        (torch.zeros(2, 2), TypeError),
    ],
)
def test_invalid_sparse_index(index, error):
    with pytest.raises(error):
        ht.rips_sparse(3, index, torch.ones(2), ties="ordered")


def test_invalid_points_and_dimension_requests():
    with pytest.raises(TypeError):
        ht.rips_points(torch.zeros(3, 2, dtype=torch.int64))
    with pytest.raises(ValueError):
        ht.rips_points(torch.zeros(2, 3, 4))
    with pytest.raises(ValueError):
        ht.rips_points(torch.zeros(2, 0))
    with pytest.raises(ValueError):
        ht.rips_points(torch.zeros(2, 1), ties="average")
    result = ht.rips_points(torch.zeros(1, 2), max_dim=0)
    with pytest.raises(ValueError):
        result.finite(dim=1)


def test_invalid_tie_policy_fails_before_reduction():
    x = torch.full((2, 1), torch.nan)
    with pytest.raises(ValueError, match="ties"):
        ht.rips_points(x, ties="average")
    with pytest.raises(ValueError, match="ties"):
        ht.rips_sparse(1, torch.tensor([[0], [0]]), torch.ones(1), ties="split")


def test_tie_errors_name_the_input_and_explain_the_alternative():
    x = torch.zeros(3, 2, 1)
    with pytest.raises(ValueError, match="cloud 0.*3 affected.*ties='ordered'"):
        ht.rips_points_batch(x)
    with pytest.raises(ValueError, match="graph.*zero edge radius.*ties='ordered'"):
        ht.rips_sparse(2, torch.tensor([[0], [1]]), torch.zeros(1))


def test_meta_tensors_need_values():
    with pytest.raises(TypeError, match="materialized"):
        ht.rips_points(torch.empty(2, 1, device="meta"))
    with pytest.raises(TypeError, match="materialized"):
        ht.rips_sparse(2, torch.empty(2, 1, dtype=torch.int64, device="meta"), torch.ones(1))


def test_equal_point_distances_after_the_cone_allow_a_gradient():
    # The first three edges join every vertex to the last point.
    # Both distances from the third point to the first two are sqrt(50).
    x = torch.tensor(
        [[0.0, 0.0], [10.0, 0.0], [5.0, 5.0], [4.0, 2.0]],
        dtype=torch.float64,
        requires_grad=True,
    )
    result = ht.rips_points(x, max_dim=1, threshold=8.0)
    assert result.edge_radius > 0.0
    result.finite(dim=0).sum().backward()
    delta = x.detach()[:3] - x.detach()[3]
    leaves = delta / torch.linalg.vector_norm(delta, dim=1, keepdim=True)
    torch.testing.assert_close(x.grad[:3], leaves)
    torch.testing.assert_close(x.grad[3], -leaves.sum(dim=0))
