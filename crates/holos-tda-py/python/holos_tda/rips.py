from . import _core
from ._coerce import _condensed, _integer, _points, _rips_options, _triplets
from .records import _class_result


def rips_points(
    points,
    max_dim=1,
    threshold=None,
    modulus=2,
    n_jobs=1,
    factorization="off",
    collapse_edges=False,
):
    """Compute Rips persistence of a Euclidean point cloud.

    Args:
        points: sequence of points, each a sequence of float coordinates of
            the same dimension.
        max_dim: highest homology dimension to compute.
        threshold: truncate the filtration at this scale. ``None`` uses the
            enclosing radius. Classes that survive through the cutoff have
            infinite death.
        modulus: coefficient field Z/p; must be a prime below 32768.
        n_jobs: reduction worker threads, or ``-1`` for every CPU the process may run on.
            1 runs the serial engine. The diagram is identical at any worker
            count.
        factorization: ``"auto"``, ``"off"``, or ``"force"`` for the
            vertex-biconnected sparse-graph split. The default is ``"off"``.
        collapse_edges: collapse dominated edges before the engine runs.
            The diagram is identical either way.
    """
    return _core.rips_points(
        *_points(points), *_rips_options(max_dim, threshold, modulus, n_jobs),
        factorization, collapse_edges,
    )[0]


def rips_condensed(
    data,
    max_dim=1,
    threshold=None,
    modulus=2,
    n_jobs=1,
    factorization="off",
    collapse_edges=False,
):
    """Compute Rips persistence of a condensed distance matrix.

    The layout is upper-triangular and row-major, the same as
    ``scipy.spatial.distance.pdist``. ``data`` is the ``n(n-1)/2`` pairwise
    distances. Other keyword arguments match ``rips_points``.
    """
    return _core.rips_condensed(
        *_condensed(data), *_rips_options(max_dim, threshold, modulus, n_jobs),
        factorization, collapse_edges,
    )[0]


def rips_sparse(
    n,
    triplets,
    max_dim=1,
    threshold=None,
    modulus=2,
    n_jobs=1,
    factorization="off",
    collapse_edges=False,
):
    """Compute Rips persistence of a sparse distance matrix.

    Vertex labels run from zero through ``n - 1``. Unused labels count as
    isolated vertices. ``triplets`` are ``(i, j, distance)`` entries.
    Pairs not listed are absent at every scale. With ``threshold=None``, all
    listed edges enter the filtration. Other keyword arguments match
    ``rips_points``.
    """
    options = _rips_options(max_dim, threshold, modulus, n_jobs)
    return _core.SparseGraph(_integer(n, "n"), *_triplets(triplets)).solve(
        *options, factorization, collapse_edges,
    )[0]


def rips_points_classes(
    points,
    max_dim=1,
    threshold=None,
    modulus=2,
    n_jobs=1,
    factorization="off",
    collapse_edges=False,
):
    """Compute a diagram and one canonical H1 basis cocycle per positive bar.

    The result is ``(bars, classes)``. Each class record includes ``group_id``,
    ``id``, ``basis_index``, ``birth``, ``death``, ``essential``, ``modulus``,
    ``scale``, ``terms``, and source ``provenance``. Equal intervals share one
    ``group_id``. A finite class is represented immediately below its death.
    Automatic circular lifting requires an odd-prime ``modulus``, such as 47.
    A supplied lift supports modulus two when continuation is not requested.
    """
    raw = _core.rips_points(
        *_points(points), *_rips_options(max_dim, threshold, modulus, n_jobs),
        factorization, collapse_edges, classes=True,
    )
    return _class_result(raw[:2])


def rips_condensed_classes(
    data,
    max_dim=1,
    threshold=None,
    modulus=2,
    n_jobs=1,
    factorization="off",
    collapse_edges=False,
):
    """Compute source-bound H1 cocycles from condensed distances.

    Automatic circular lifting requires an odd-prime ``modulus``, such as 47.
    A supplied lift supports modulus two when continuation is not requested.
    """
    raw = _core.rips_condensed(
        *_condensed(data), *_rips_options(max_dim, threshold, modulus, n_jobs),
        factorization, collapse_edges, classes=True,
    )
    return _class_result(raw[:2])


def rips_sparse_classes(
    n,
    triplets,
    max_dim=1,
    threshold=None,
    modulus=2,
    n_jobs=1,
    factorization="off",
    collapse_edges=False,
):
    """Compute source-bound H1 cocycles from sparse distances.

    Automatic circular lifting requires an odd-prime ``modulus``, such as 47.
    A supplied lift supports modulus two when continuation is not requested.
    """
    options = _rips_options(max_dim, threshold, modulus, n_jobs)
    raw = _core.SparseGraph(_integer(n, "n"), *_triplets(triplets)).solve(
        *options, factorization, collapse_edges, classes=True,
    )
    return _class_result(raw[:2])


def max_vertices(max_dim=1, modulus=2):
    """Return the most points whose simplex indices fit the engine.

    The engine numbers simplices through dimension ``max_dim + 1`` with a 64-bit
    index. Over odd primes it stores the coefficient next to the index, which
    leaves fewer index bits than Z/2 has. With ``max_dim=2``, Z/2 allows
    145056 points and Z/32749 allows 10782.

    The result bounds the index capacity only. It does not estimate memory
    or running time.

    Args:
        max_dim: highest homology dimension to compute.
        modulus: coefficient field Z/p; must be a prime below 32768.

    Raises:
        ValueError: if either argument is not an integer or ``modulus``
            is not a prime below 32768.
    """
    return _core.max_vertices(_integer(max_dim, "max_dim"), _integer(modulus, "modulus"))
