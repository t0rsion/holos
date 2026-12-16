"""Right derivatives of Rips intervals."""

from typing import NamedTuple, Optional

from . import _core
from ._coerce import _float_vector, _is_integer, _rips_options, _triplets


class DirectionalBar(NamedTuple):
    """An interval's limiting endpoints and right derivatives at time zero.

    opening_order is 0 for a bar present at time zero, 1 for a lifetime
    that opens linearly, and 2 for one that opens quadratically.
    An infinite death has no velocity.
    """

    dim: int
    birth: float
    death: float
    birth_velocity: float
    death_velocity: Optional[float]
    opening_order: int


def rips_directional_sparse(
    n, triplets, velocities, *, max_dim=1, threshold=None, modulus=2, n_jobs=1
):
    """Compute right derivatives of persistence intervals on a weighted graph.

    Use the same (u, v, weight) rows as rips_sparse. List each unordered
    pair once. At time t, row i has weight w + t * velocities[i].
    Weights and velocities must be finite. A zero weight cannot decrease.
    At a fixed threshold, an edge on the threshold cannot move above it.

    For sufficiently small positive t, add t times each returned velocity
    to its finite endpoint to recover the diagram in real arithmetic.
    The computation orders (weight, velocity) pairs without taking a step.
    It uses the float64 values of the inputs.

    Returns a list of DirectionalBar records in order of dimension, birth,
    birth velocity, death, and death velocity. Rows describe a multiset.
    Equal intervals can have different velocities. An infinite death means
    the interval persists through the cutoff or the entire graph.
    """
    if not _is_integer(n) or n < 0:
        raise ValueError("n must be a nonnegative integer")
    options = _rips_options(max_dim, threshold, modulus, n_jobs)
    edges, count = _triplets(triplets)
    rates, size = _float_vector(velocities, "velocities")
    if size != count:
        raise ValueError(f"expected one velocity per edge, got {size} for {count} edges")
    rows = _core.rips_directional_sparse(n, edges, count, rates, *options)
    return [DirectionalBar(*row, int(row[1] == row[2])) for row in rows]
