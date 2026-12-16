"""H1 homology representative cycles."""

try:
    import numpy as np
except ImportError:
    np = None

from . import _core
from ._coerce import (
    _check_square_distances,
    _condensed,
    _float64_array,
    _integer,
    _points,
    _rips_options,
    _triplets,
    _upper_triangle,
)


def rips_cycles(
    X,
    max_dim=1,
    threshold=None,
    modulus=2,
    n_jobs=1,
    distance_matrix=False,
):
    """Compute Rips persistence and one homology cycle per H1 bar.

    This function requires numpy.

    Args:
        X: an ``(n, d)`` point cloud, or an ``(n, n)`` symmetric distance
            matrix when ``distance_matrix`` is true.
        max_dim: highest homology dimension of the diagram. It must be at
            least 1.
        threshold: truncate the filtration at this scale. ``None`` uses the
            enclosing radius.
        modulus: coefficient field Z/p; must be a prime below 32768.
        n_jobs: reduction worker threads for dimensions above 1, or ``-1``
            for every CPU the process may run on.
        distance_matrix: treat ``X`` as a distance matrix.

    Returns:
        A pair ``(diagram, cycles)``. The diagram is a list of
        ``(dim, birth, death)`` tuples in canonical order. ``cycles`` holds
        one ``(k, 3)`` int64 array for each H1 bar, in the order of the H1
        bars in the diagram. A row ``[u, v, c]`` is the edge from vertex
        ``u`` to vertex ``v`` with ``u < v`` and coefficient ``c`` in 1
        through ``modulus - 1``.

    The cycle of a bar has boundary zero. Its latest edge in filtration
    order is the bar's birth edge, with coefficient one. A finite bar's
    cycle is a boundary at the death scale. Edge collapse is not supported,
    and the cycles are not canonical: any other basis of the same bars is
    as valid.
    """
    if np is None:
        raise ImportError("holos_tda.rips_cycles requires numpy.")
    matrix = _float64_array(X, "X must be a two-dimensional array")
    if matrix.ndim != 2:
        raise ValueError("X must be a two-dimensional array")
    options = _rips_options(max_dim, threshold, modulus, n_jobs)
    if distance_matrix:
        _check_square_distances(matrix)
        if matrix.shape[0] == 0:
            return rips_cycles_sparse(0, [], *options)
        function, args = _core.rips_condensed, _condensed(_upper_triangle(matrix))
    else:
        function, args = _core.rips_points, _points(matrix)
    bars, _, cycles = function(*args, *options, cycles=True)
    return bars, _cycle_arrays(cycles)


def rips_cycles_sparse(
    n,
    triplets,
    max_dim=1,
    threshold=None,
    modulus=2,
    n_jobs=1,
):
    """Compute Rips persistence and one homology cycle per H1 bar from sparse distances.

    ``n`` is the vertex count. ``triplets`` are ``(u, v, distance)`` entries.
    Pairs not listed are absent at every scale. With ``threshold=None``, all
    listed edges enter the filtration. The result matches ``rips_cycles``.
    """
    if np is None:
        raise ImportError("holos_tda.rips_cycles_sparse requires numpy.")
    n = _integer(n, "n")
    if n < 0:
        raise ValueError("n must be a nonnegative integer")
    options = _rips_options(max_dim, threshold, modulus, n_jobs)
    bars, _, cycles = _core.SparseGraph(n, *_triplets(triplets)).solve(*options, cycles=True)
    return bars, _cycle_arrays(cycles)


def _cycle_arrays(cycles):
    return [np.array(terms, dtype=np.int64).reshape(-1, 3) for terms in cycles]
