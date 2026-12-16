"""Differentiate Rips endpoints with respect to points or edge weights.

The CPU solver selects edges in float64. The result stays on the input
device, which must support float64. Gradients use the input dtype.
Use eager mode and treat the returned tensors as read-only. Keep gradual
underflow enabled during both the forward and backward passes.
"""

from dataclasses import dataclass, field
from typing import Optional

try:
    import numpy as np
    import torch
except ModuleNotFoundError as error:
    if error.name not in {"numpy", "torch"}:
        raise
    raise ImportError("install holos-tda[torch] to use holos_tda.torch") from error

from . import _core
from ._coerce import _is_integer, _pack_triplet_columns, _rips_options
from .batch import DiagramBatch, _check_dim, _pack_clouds, _point_batch
from .witness import (
    H1Interval,
    _Sample,
    _check_keep_source,
    _diagram_interval,
    _h1_witness,
)


def _index(value):
    # torch.where and argmax can supply scalar row indices. Keep the dtype
    # distinction so the shared index checks reject booleans and floats.
    if isinstance(value, torch.Tensor) and value.ndim == 0:
        _require_tensor(value, "index")
        return value.item()
    return value


@dataclass(frozen=True, eq=False)
class Diagram:
    """Persistence intervals and the edges that determine their endpoints.

    Rows of bars contain dimension, birth, and death. The two vertex pairs
    in edges[i] give the birth and death edges of row i. For a sparse input,
    edge_rows[i] gives their positions in the original weight vector.
    H0 births and infinite deaths use -1 for each missing index.

    With the graph and cutoff fixed, each finite weight can change by less
    than edge_radius without changing the assignments. This bound applies
    to the actual distances after rounding. It can be zero.
    """

    bars: torch.Tensor
    edges: torch.Tensor
    edge_rows: Optional[torch.Tensor]
    edge_radius: float
    max_dim: int
    _sample: _Sample = field(repr=False)

    def _native_batch(self):
        sample = self._sample
        offsets = np.array([0, len(sample.bars)], dtype=np.intp)
        return DiagramBatch(sample.bars, offsets, self.max_dim, sample.threshold, sample.modulus)

    def lifetime_rows(self, k, *, dim=1):
        """Return a NumPy vector of row indices in bars, with -1 for padding."""
        return self._native_batch().lifetime_rows(k, dim=dim)[0]

    def lifetimes(self, k, *, dim=1):
        """Return the k longest finite lifetimes in descending order, padded with zeros.

        Tied lifetimes follow diagram order. Gradients use the selected rows.
        The ranking can change inside the edge radius.
        """
        return _lifetimes(self.bars, self._native_batch(), k, dim)[0]

    def h1_interval(self, row) -> H1Interval:
        """Return the H1 interval that contains one full-diagram row.

        The query uses the diagram and does not require keep_source=True.
        """
        return _diagram_interval(self._sample.bars, _index(row))

    def h1_witness(self, row, *, basis_index=None, artifact=None):
        """Check an H1 interval from the forward pass with keep_source=True.

        Pass a nonnegative row in bars, such as an index from lifetime_rows.
        Filtering with finite changes row numbers. For repeated intervals,
        set basis_index to select a canonical basis class. The proof
        checks the interval on the original graph. It does not certify a
        gradient or the choice of endpoint edges at ties.

        Pass artifact bytes to check a saved proof instead of building one.
        """
        return _h1_witness(self._sample, _index(row), _index(basis_index), artifact)

    def h1_coordinate(self, row, *, basis_index=None, integral_lift=None, artifact=None):
        """Check a circular coordinate for the saved graph at the selected H1 row.

        Set keep_source=True in the forward pass. Use an odd prime for
        automatic lifting. If the search fails, or with modulus 2, pass
        an integer cocycle as (u, v, coefficient) rows in integral_lift.
        A saved coordinate artifact contains its own lift. Phases are
        in turns and lie outside the autograd graph.
        """
        return _h1_witness(
            self._sample, _index(row), _index(basis_index), artifact,
            coordinate=True, integral_lift=integral_lift,
        )

    def finite(self, dim=1):
        """Return finite (birth, death) rows in one dimension."""
        _check_dim(dim, self.max_dim)
        mask = (self.bars[:, 0] == dim) & self.bars[:, 2].isfinite()
        return self.bars[mask, 1:]

    def surviving_births(self, dim=1):
        """Return the births of intervals that survive the cutoff."""
        _check_dim(dim, self.max_dim)
        mask = (self.bars[:, 0] == dim) & self.bars[:, 2].isinf()
        return self.bars[mask, 1]


@dataclass(frozen=True, eq=False)
class Batch:
    """Packed diagrams with local vertex indices, in input order.

    Indexing returns a Diagram. The read-only NumPy arrays in native hold
    the same bars and offsets on the CPU. Each entry of edge_radii bounds
    the changes in one cloud's distances.
    """

    bars: torch.Tensor
    edges: torch.Tensor
    edge_radii: np.ndarray
    native: DiagramBatch

    def __len__(self):
        return len(self.native)

    def __getitem__(self, i):
        i = _index(i)
        span = self.native._slice(i)
        return Diagram(
            self.bars[span], self.edges[span], None,
            float(self.edge_radii[int(i)]), self.native.max_dim, self.native._sample(i),
        )

    def h1_interval(self, sample, row) -> H1Interval:
        """Return the H1 interval that contains one row in a sample diagram."""
        return self[sample].h1_interval(row)

    def h1_witness(self, sample, row, *, basis_index=None, artifact=None):
        """Check an interval from one sample. See Diagram.h1_witness."""
        return self[sample].h1_witness(row, basis_index=basis_index, artifact=artifact)

    def h1_coordinate(
        self, sample, row, *, basis_index=None, integral_lift=None, artifact=None
    ):
        """Check a circular coordinate for one sample. See Diagram.h1_coordinate."""
        return self[sample].h1_coordinate(
            row, basis_index=basis_index, integral_lift=integral_lift,
            artifact=artifact,
        )

    def lifetime_rows(self, k, *, dim=1):
        """Return local diagram rows as a NumPy array, with -1 for padding."""
        return self.native.lifetime_rows(k, dim=dim)

    def lifetimes(self, k, *, dim=1):
        """Return the k longest finite lifetimes per cloud, padded with zeros.

        Tied lifetimes follow the diagram order. Gradients use the selected
        rows. The edge radius does not control the ranking of lifetimes.
        """
        return _lifetimes(self.bars, self.native, k, dim)


def _lifetimes(bars, native, k, dim):
    cloud, rank, rows = native._longest(k, dim)
    k = int(k)
    order = torch.from_numpy(rows).to(bars.device, torch.long, non_blocking=True)
    selected = bars.index_select(0, order)
    lengths = selected[:, 2] - selected[:, 1]
    positions = torch.from_numpy(cloud * k + rank).to(bars.device, torch.long, non_blocking=True)
    flat = lengths.new_zeros(len(native) * k)
    flat.index_copy_(0, positions, lengths)
    return flat.view(len(native), k)


class _Distances(torch.autograd.Function):
    @staticmethod
    def forward(ctx, delta, native, input_dtype):
        ctx.save_for_backward(delta)
        ctx.input_dtype = input_dtype
        return native

    @staticmethod
    def backward(ctx, gradient):
        (delta,) = ctx.saved_tensors
        if not delta.numel():
            return delta, None, None
        scale = delta.detach().abs().amax(dim=1, keepdim=True)
        scaled = delta / scale
        length = torch.linalg.vector_norm(scaled, dim=1, keepdim=True)
        seed = gradient[:, None]
        if ctx.input_dtype == torch.float32:
            # All nonzero ratios of float32 differences are normal in float64.
            return seed * (scaled / length), None, None
        # Move part of the seed into the divisor before a tiny component
        # rounds to zero. Cap the gain so the divisor stays normal. Below
        # 2**-52 even the smallest nonzero component needs no gain.
        gain = seed.detach().abs().clamp(1.0, 2.0**1023)
        gain = torch.where(scale < 2.0, gain.clamp_max(2.0**53), gain)
        gain = torch.where(scale < 2.0**-52, 1.0, gain)
        return (delta / (scale / gain)) * ((seed / gain) / length), None, None


def _require_tensor(values, name):
    if not isinstance(values, torch.Tensor) or values.layout != torch.strided:
        raise TypeError(f"{name} must be a dense tensor")
    if values.is_nested or values.is_meta:
        raise TypeError(f"{name} must be a materialized, rectangular tensor")


def _require_float(values, name, ndim):
    _require_tensor(values, name)
    if values.dtype not in (torch.float32, torch.float64):
        raise TypeError(f"{name} must have dtype float32 or float64")
    if values.ndim != ndim:
        raise ValueError(f"{name} must have {ndim} dimensions")


def _validate_policy(ties):
    if ties not in ("error", "ordered"):
        raise ValueError("ties must be 'error' or 'ordered'")


def _check_radius(ties, radii):
    if ties == "ordered":
        return
    invalid = np.flatnonzero(~(np.asarray(radii) > 0))
    if invalid.size:
        which = "graph" if np.isscalar(radii) else f"cloud {invalid[0]}"
        if invalid.size > 1:
            which += f" (first of {invalid.size} affected clouds)"
        raise ValueError(
            f"{which} has zero edge radius. Check for duplicates, equal or zero "
            "weights, and edges at the cutoff. Use ties='ordered' to "
            "differentiate the fixed edge assignments."
        )


def _point_indices(native, pairs, n, device):
    rows, ends = np.nonzero(pairs[:, :, 0] >= 0)
    start = np.repeat(np.arange(len(native), dtype=np.intp) * n, np.diff(native.offsets))
    # Advanced indexing gives each call a private copy of the local vertex pairs.
    indices = pairs[rows, ends]
    indices += start[rows, None]
    u, v = torch.as_tensor(indices.T, device=device)
    slots = torch.as_tensor(3 * rows + 1 + ends, dtype=torch.long, device=device)
    return u, v, slots


def _point_values(x, native, pairs):
    flat = torch.tensor(native.bars.reshape(-1), device=x.device)
    if torch.is_grad_enabled() and x.requires_grad:
        batch, n, d = x.shape
        u, v, slots = _point_indices(native, pairs, n, x.device)
        points = x.reshape(batch * n, d).double()
        delta = points.index_select(0, u) - points.index_select(0, v)
        distances = _Distances.apply(delta, flat.index_select(0, slots), x.dtype)
        flat.index_copy_(0, slots, distances)
    return flat.view(-1, 3)


def rips_points_batch(
    clouds, *, max_dim=1, threshold=None, modulus=2, n_jobs=1, ties="error",
    keep_source=False,
):
    """Compute differentiable diagrams for a (samples, points, coordinates) tensor.

    Use float32 or float64 coordinates. n_jobs limits the total worker
    count. With multiple clouds, each reduction uses one worker.
    Each cloud has its own enclosing radius unless threshold is set.
    See rips_points for ties and keep_source.
    """
    _require_float(clouds, "clouds", 3)
    _validate_policy(ties)
    _check_keep_source(keep_source)
    options = _rips_options(max_dim, threshold, modulus, n_jobs)
    blocks = _pack_clouds(clouds.detach().resolve_neg().cpu().numpy())
    bars, offsets, vertices, radii = _core.point_pairs(blocks, *options)
    radii = np.frombuffer(radii, dtype=np.float64)
    _check_radius(ties, radii)
    native = _point_batch(bars, offsets, options, blocks if keep_source else None)
    del blocks
    pairs = np.frombuffer(vertices, dtype=np.int64).reshape(-1, 2, 2)
    values = _point_values(clouds, native, pairs)
    return Batch(values, torch.tensor(pairs, device=clouds.device), radii, native)


def rips_points(
    points, *, max_dim=1, threshold=None, modulus=2, n_jobs=1, ties="error",
    keep_source=False,
):
    """Compute a differentiable diagram for a (points, coordinates) tensor.

    Use float32 or float64 coordinates. n_jobs limits CPU workers.
    Set keep_source=True to retain float64 coordinates for h1_witness.
    By default a zero edge radius raises ValueError. With ties="ordered",
    edges of equal weight enter in descending order of their larger
    vertex, then their smaller vertex.
    Gradients hold the edge assignments and cutoff membership fixed.
    They can depend on labels. They do not account for new bars that open
    from zero lifetime. For a specified direction of point motion, use
    holos_tda.rips_directional_points outside autograd.
    """
    _require_float(points, "points", 2)
    return rips_points_batch(
        points.unsqueeze(0), max_dim=max_dim, threshold=threshold,
        modulus=modulus, n_jobs=n_jobs, ties=ties, keep_source=keep_source,
    )[0]


def _graph_inputs(n, index, weights):
    if not _is_integer(n) or n < 0:
        raise ValueError("n must be a nonnegative integer")
    _require_float(weights, "weights", 1)
    _require_tensor(index, "edge_index")
    if index.dtype not in (torch.int32, torch.int64):
        raise TypeError("edge_index must have dtype int32 or int64")
    if index.shape != (2, len(weights)):
        raise ValueError("edge_index must have shape (2, number of weights)")
    vertices = index.detach().resolve_neg().cpu().numpy()
    values = weights.detach().resolve_neg().cpu().numpy()
    return _pack_triplet_columns(*vertices, values)


def rips_sparse(
    n, edge_index, weights, *, max_dim=1, threshold=None, modulus=2,
    n_jobs=1, ties="error", keep_source=False,
):
    """Compute a differentiable diagram for n vertices with learned weights.

    Each column of the integer tensor edge_index gives one unordered
    pair. List each pair once. The corresponding entry of the vector
    weights must be finite and nonnegative. Absent pairs stay absent.
    The result uses the device of weights. See rips_points for tie handling.
    Set keep_source=True to retain the full graph for h1_witness.
    """
    _validate_policy(ties)
    _check_keep_source(keep_source)
    options = _rips_options(max_dim, threshold, modulus, n_jobs)
    data = _graph_inputs(n, edge_index, weights)
    bars, links, radius = _core.sparse_pairs(n, data, len(weights), *options)
    _check_radius(ties, radius)
    index = np.frombuffer(data, dtype=np.int64, count=2 * len(weights)).reshape(2, -1)
    rows = np.frombuffer(links, dtype=np.int64).reshape(-1, 2)
    r, e = np.nonzero(rows >= 0)
    ids = rows[r, e]
    pairs = np.full((*rows.shape, 2), -1, dtype=np.int64)
    pairs[r, e] = np.sort(index[:, ids].T, axis=1)
    device = weights.device
    native = np.frombuffer(bars, dtype=np.float64)
    values = torch.tensor(native, device=device)
    if torch.is_grad_enabled() and weights.requires_grad:
        slots = torch.tensor(3 * r + 1 + e, dtype=torch.long, device=device)
        selected = weights.double().index_select(0, torch.tensor(ids, device=device))
        # Match the solver's positive zero even when the input contains -0.0.
        values.index_copy_(0, slots, selected + 0.0)
    graph = ("sparse", data, int(n), len(weights)) if keep_source else None
    sample = _Sample(native.reshape(-1, 3), options[1], options[2], graph)
    return Diagram(
        values.view(-1, 3), torch.tensor(pairs, device=device), torch.tensor(rows, device=device),
        radius, options[0], sample,
    )
