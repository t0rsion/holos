"""The ``ripser`` function with the ripser.py call signature and result."""

import math

try:
    import numpy as np
except ImportError:
    np = None

from . import _core
from ._coerce import (
    _VERTEX_BIRTHS,
    _check_numpy_values,
    _check_square_distances,
    _float64_array,
    _is_integer,
    _n_jobs,
    _pack_triplet_columns,
    _point_array,
    _points,
    _real,
    _upper_triangle,
)
from .cycles import _cycle_arrays

_MODULUS_LIMIT = 1 << 15
_METRIC_ALIASES = {"l2": "euclidean", "l1": "cityblock", "manhattan": "cityblock"}


def ripser(
    X,
    maxdim=1,
    thresh=math.inf,
    coeff=2,
    distance_matrix=False,
    do_cocycles=False,
    metric="euclidean",
    n_perm=None,
    do_cycles=False,
    n_jobs=1,
):
    """Compute Rips persistence with the ripser.py call signature and result.

    Arguments and result keys follow ``ripser.ripser`` from ripser.py 0.6,
    except ``do_cycles``, ``n_jobs``, and the ``cycles`` key, which ripser.py
    does not have. This function requires NumPy. Sparse input and metrics
    other than Euclidean also require SciPy.

    Holos computes in float64 and ripser.py in float32, so diagram values
    can differ in the last float32 bits, and a bar shorter than float32
    resolution can appear here and not in ripser.py. Rows within each
    dimension follow the holos canonical order: by birth, then death.

    Args:
        X: an ``(n, d)`` point cloud, or an ``(n, n)`` distance matrix when
            ``distance_matrix`` is true. A distance matrix is a dense array
            or a SciPy sparse matrix. A dense matrix must be exactly
            symmetric. Missing sparse entries and stored positive infinity
            mark absent edges. SciPy sums duplicate coordinates first.
            Entries stored in both triangles must then agree. The
            diagonal must be zero because holos does not support vertex
            births.
        maxdim: highest homology dimension to compute.
        thresh: truncate the filtration at this scale. ``numpy.inf`` uses
            the enclosing radius for dense input, as ripser.py does, and
            every listed finite edge for sparse input.
        coeff: the prime ``p`` of the coefficient field Z/p; must be below
            32768.
        distance_matrix: treat ``X`` as a distance matrix.
        do_cocycles: return one H1 representative cocycle per H1 bar. Holos
            exposes H1 cocycles only, so ``maxdim`` must be at most 1.
        metric: ``"euclidean"``, ``"precomputed"`` (the same as
            ``distance_matrix=True``), or a metric that
            ``scipy.spatial.distance.cdist`` accepts. ``"l2"``, ``"l1"``,
            and ``"manhattan"`` name the Euclidean and city-block metrics.
            With ``n_perm``, ``"seuclidean"`` uses the sample variances of the
            full point cloud. ``"mahalanobis"`` uses its inverse covariance
            matrix.
            Negative distances and NaN are invalid. Positive infinity
            marks an absent edge.
        n_perm: the size of a greedy farthest-point subsample that starts
            at index 0. Ties favor the lowest unselected index. ``None``
            or 0 uses every point in input order. Sparse input does not
            support a subsample.
        do_cycles: return one H1 homology cycle per H1 bar. ``maxdim`` must
            be at least 1.
        n_jobs: worker count passed to the underlying Rips function. ``-1``
            uses every CPU the process may run on.

    Returns:
        A dict with these keys:

        ``dgms``: one ``(k, 2)`` float64 array per dimension 0 through
        ``maxdim``. An essential class has death ``numpy.inf``.

        ``cocycles``: one list per dimension. Every list is empty unless
        ``do_cocycles`` is true. Then ``cocycles[1][k]`` is an ``(m, 3)``
        int64 array of ``[i, j, value]`` rows for ``dgms[1][k]``, with
        ``i > j`` and ``value`` in 0 through ``coeff - 1``. The rows use the
        ripser.py orientation. A finite bar's cocycle lives at the largest
        float64 below its death, so it can use edges born after the bar.
        Pass ``numpy.nextafter(death, 0)`` as the scale to
        ``circular_coordinates``. An essential bar's cocycle lives at the
        smaller of the threshold and the largest distance. With
        ``n_perm``, vertex ``i`` is input point ``idx_perm[i]``.

        ``num_edges``: the number of edges no longer than the threshold,
        or than the enclosing radius when ``thresh`` is infinite and the
        input is dense.

        ``dperm2all``: the ``(n_perm, n)`` float64 distances from the
        subsample to every point. Without ``n_perm``, it is the full
        float64 distance matrix, or the sparse input itself.

        ``idx_perm``: the subsample indices, or ``numpy.arange(n)``.

        ``r_cover``: the covering radius of the subsample, which is the
        largest distance from a point to its nearest subsample point. It
        is 0.0 without ``n_perm``.

        ``cycles``: present only when ``do_cycles`` is true. ``cycles[k]``
        is an ``(m, 3)`` int64 array of ``[u, v, c]`` rows for
        ``dgms[1][k]``, with ``u < v`` and ``c`` in 1 through ``coeff - 1``.
        The rows use the holos orientation, which differs from the
        ``cocycles`` rows. See ``rips_cycles`` for the properties of a
        cycle.

    Raises:
        ImportError: numpy is missing, or ``metric`` needs SciPy and SciPy
            is missing.
        ValueError: an argument or the input matrix is invalid.
    """
    if np is None:
        raise ImportError("holos_tda.ripser requires numpy.")
    _check_options(maxdim, coeff, do_cocycles, do_cycles)
    thresh = _real(thresh, "thresh")
    options = dict(
        max_dim=int(maxdim),
        threshold=None if thresh == math.inf else thresh,
        modulus=int(coeff),
        threads=_n_jobs(n_jobs),
        classes=bool(do_cocycles and maxdim == 1),
        cycles=bool(do_cycles),
    )
    if n_perm is not None and not _is_integer(n_perm):
        raise ValueError("n_perm must be an integer or None")
    if metric == "precomputed":
        distance_matrix = True
    if distance_matrix and _is_sparse(X):
        solved = _solve_sparse(X, n_perm, options)
    else:
        solved = _solve_dense(X, distance_matrix, metric, n_perm, options)
    return _result(solved, options)


def _result(solved, options):
    (bars, records, cycles), count, matrix, indices, radius = solved
    maxdim = options["max_dim"]
    cocycles = [[] for _ in range(maxdim + 1)]
    if options["classes"]:
        cocycles[1] = _h1_cocycles(bars, records, options["modulus"])
    result = {
        "dgms": _diagrams(bars, maxdim),
        "cocycles": cocycles,
        "num_edges": count,
        "dperm2all": matrix,
        "idx_perm": indices,
        "r_cover": radius,
    }
    if options["cycles"]:
        result["cycles"] = _cycle_arrays(cycles)
    return result


def _check_options(maxdim, coeff, do_cocycles, do_cycles):
    if not _is_integer(maxdim) or maxdim < 0:
        raise ValueError("maxdim must be a nonnegative integer")
    if int(maxdim) >= np.iinfo(np.intp).max // np.dtype(np.intp).itemsize:
        raise ValueError("maxdim is too large for the result lists")
    if not _is_supported_prime(coeff):
        raise ValueError("coeff must be a prime below 32768")
    if do_cocycles and maxdim >= 2:
        raise ValueError(
            "do_cocycles requires maxdim of at most 1 because holos returns "
            "H1 cocycles only"
        )
    if do_cycles and maxdim < 1:
        raise ValueError("do_cycles requires maxdim of at least 1")


def _is_supported_prime(value):
    if not _is_integer(value) or not 2 <= value < _MODULUS_LIMIT:
        return False
    value = int(value)
    return all(value % divisor for divisor in range(2, math.isqrt(value) + 1))


def _is_sparse(X):
    if type(X) in (np.ndarray, list, tuple):
        return False
    try:
        from scipy.sparse import issparse
    except ImportError:
        return False
    return issparse(X)


def _solve_sparse(X, n_perm, options):
    if n_perm:
        raise ValueError("n_perm is not supported for sparse distance matrices")
    if np.iscomplexobj(X):
        raise ValueError("distances must be real")
    _check_numpy_values(getattr(X, "data", None))
    n = X.shape[0]
    if X.shape != (n, n):
        raise ValueError("a sparse distance matrix must be square")
    graph = _core.SparseGraph(n, *_sparse_triplets(X))
    result = graph.solve(**options)
    count = graph.num_edges(options["threshold"])
    return result, count, X, np.arange(n), 0.0


def _sparse_triplets(X):
    row, col, data = _sparse_columns(X)
    present = data != np.inf
    if not present.all():
        row, col, data = row[present], col[present], data[present]
    return _pack_triplet_columns(row, col, data), len(data)


def _sparse_columns(X):
    coo = X.tocoo(copy=False)
    # In-place edits to COO indices can leave the canonical flag set.
    if not _strictly_sorted(coo.row, coo.col):
        coo = coo.copy()
        coo.has_canonical_format = False
        coo.sum_duplicates()
    r, c = coo.row, coo.col
    data = np.asarray(coo.data, dtype=np.float64)
    diagonal = r == c
    if diagonal.any():
        if np.any(data[diagonal] != 0.0):
            raise ValueError(_VERTEX_BIRTHS)
        off = ~diagonal
        r, c, data = r[off], c[off], data[off]
    if (r < c).all() or (r > c).all():
        return r, c, data
    return _merge_triangles(r, c, data)


def _strictly_sorted(r, c):
    # COO can store sorted, unique coordinates without marking them canonical.
    return ((r[:-1] < r[1:]) | ((r[:-1] == r[1:]) & (c[:-1] < c[1:]))).all()


def _merge_triangles(row, col, data):
    lo, hi = np.minimum(row, col), np.maximum(row, col)
    order = np.lexsort((hi, lo))
    lo, hi, values = lo[order], hi[order], data[order]
    same = (lo[1:] == lo[:-1]) & (hi[1:] == hi[:-1])
    conflicts = same & (values[1:] != values[:-1])
    if conflicts.any():
        k = int(conflicts.argmax())
        i, j = hi[k], lo[k]
        raise ValueError(
            f"sparse distance matrix entries ({i}, {j}) and ({j}, {i}) differ"
        )
    keep = np.concatenate(([True], ~same))
    return lo[keep], hi[keep], values[keep]


def _dense_input(X, distance_matrix, metric):
    if distance_matrix:
        data = _float64_array(X, "X must be a two-dimensional array")
        _check_square_distances(data)
        return data, "precomputed"
    data = _point_array(X, "a point cloud must be a two-dimensional array")
    metric = _METRIC_ALIASES.get(metric, metric)
    if metric != "euclidean" and not np.isfinite(data).all():
        raise ValueError("point coordinates must be finite")
    return data, metric


def _solve_dense(X, distance_matrix, metric, n_perm, options):
    data, metric = _dense_input(X, distance_matrix, metric)
    if n_perm:
        return _solve_sample(data, metric, n_perm, options)

    n = len(data)
    if metric == "euclidean":
        result, count, buf = _core.ripser_points(*_points(data), **options)
        matrix = np.frombuffer(buf, dtype=np.float64).reshape(n, n)
    else:
        matrix = _distance_matrix(data, metric)
        graph = (
            _threshold_graph(matrix, options["threshold"]) if distance_matrix else None
        )
        if graph is None:
            result, count = _solve_condensed(matrix, options)
        else:
            result, count = graph.solve(**options), graph.num_edges()
    return result, count, matrix, np.arange(n), 0.0


def _solve_sample(data, metric, n_perm, options):
    n = len(data)
    if not 0 < n_perm <= n:
        raise ValueError(f"n_perm must be an integer from 1 to the point count {n}")
    # The solver only sees the selected submatrix.
    if metric == "precomputed" and data.min() < 0.0:
        raise ValueError("distances must be non-negative")
    rows = _distance_rows(data, metric)
    indices, radius, matrix = _greedy_permutation(rows, n, int(n_perm))
    sample = matrix[:, indices]
    if callable(metric) and options["threshold"] is None:
        # Count edges at the radius of the same strict upper triangle
        # the solver reads. Keep the callable's raw rows in dperm2all.
        for i, row in enumerate(sample):
            row[i] = 0.0
            row[:i] = sample[:i, i]
    result, count = _solve_condensed(sample, options)
    return result, count, matrix, indices, radius


def _solve_condensed(matrix, options):
    # A zero-length condensed input denotes one vertex.
    if not len(matrix):
        return _core.SparseGraph(0, b"", 0).solve(**options), 0
    packed = _upper_triangle(matrix).tobytes()
    edges = np.frombuffer(packed, dtype=np.float64)
    result = _core.rips_condensed(packed, len(edges), **options)
    limit = options["threshold"]
    if limit is None:
        limit = float(matrix.max(axis=1).min())
    count = int(np.count_nonzero(edges <= min(limit, np.finfo(np.float64).max)))
    return result, count


def _threshold_graph(matrix, limit):
    n = len(matrix)
    if n <= 64 or limit is None or not math.isfinite(limit) or limit < 0:
        return None
    # Packing two labels and a weight per edge costs more than a dense
    # triangle at high density. Check a sample before scanning all pairs.
    sample = matrix[:: max(1, n // 64)]
    if np.count_nonzero(sample <= limit) > sample.size // 8:
        return None
    pairs = _threshold_pairs(matrix, limit)
    if pairs is None:
        return None
    u, v = pairs
    weights = matrix[u, v]
    # Negative weights survive the cutoff. Let the condensed reader
    # report their original positions.
    if np.any(weights < 0):
        return None
    return _core.SparseGraph(n, _pack_triplet_columns(u, v, weights), len(u))


def _threshold_pairs(matrix, limit):
    """Return upper-triangle labels in row order for at most one eighth of the pairs."""
    n = len(matrix)
    height = min(128, max(1, (1 << 18) // n))
    labels = np.arange(height)
    upper = labels[:, None] < labels
    rows, cols = [], []
    remaining = n * (n - 1) // 16
    for start in range(0, n, height):
        panel = matrix[start : start + height, start:]
        active = np.less_equal(panel, limit, order="C")
        # Only the leading square touches the diagonal.
        h = len(active)
        active[:, :h] &= upper[:h, :h]
        remaining -= np.count_nonzero(active)
        if remaining < 0:
            return None
        u, v = np.divmod(np.flatnonzero(active), n - start)
        del active
        u += start
        v += start
        rows.append(u)
        cols.append(v)
    return np.concatenate(rows), np.concatenate(cols)


def _distance_matrix(data, metric):
    if metric == "precomputed":
        return data
    n = len(data)
    _, pdist, squareform = _scipy_distances()
    # SciPy decodes an empty condensed vector as a one-point matrix.
    return squareform(pdist(data, metric=metric))[:n, :n]


def _distance_rows(data, metric):
    """Compute only rows chosen by the greedy permutation."""
    if metric == "precomputed":
        return data.__getitem__
    if metric == "euclidean":
        args = _points(data)
        return lambda i: np.frombuffer(_core.euclidean_row(*args, i), dtype=np.float64)
    cdist, _, _ = _scipy_distances()
    options = _sampling_metric_options(data, metric)

    def scipy_row(i):
        row = cdist(data[i : i + 1], data, metric=metric, **options)[0]
        minimum = row.min()
        if np.isnan(minimum):
            raise ValueError(f"NaN distance from vertex {i}")
        if minimum < 0.0:
            raise ValueError(f"distances from vertex {i} must be non-negative")
        # Match squareform's exact diagonal even if cosine distance rounds up.
        if isinstance(metric, str):
            row[i] = 0.0
        return row

    return scipy_row


def _sampling_metric_options(data, metric):
    # cdist estimates V and VI from both inputs, counting the sampled row twice.
    if not isinstance(metric, str):
        return {}
    name = metric.lower()
    if name in {"seuclidean", "se", "s", "test_seuclidean"}:
        if len(data) < 2:
            raise ValueError("standardized Euclidean distance needs at least two points")
        return {"V": np.var(np.ascontiguousarray(data), axis=0, ddof=1)}
    if name in {"mahalanobis", "mahal", "mah", "test_mahalanobis"}:
        if len(data) <= data.shape[1]:
            raise ValueError("Mahalanobis distance needs more points than dimensions")
        covariance = np.atleast_2d(np.cov(np.ascontiguousarray(data).T))
        return {"VI": np.linalg.inv(covariance).T.copy()}
    return {}


def _scipy_distances():
    try:
        from scipy.spatial.distance import cdist, pdist, squareform
    except ImportError as error:
        raise ImportError("metrics other than Euclidean require scipy.") from error
    return cdist, pdist, squareform


def _greedy_permutation(rows, n, n_perm):
    """Choose farthest points without replacement, starting at index 0."""
    idx_perm = np.zeros(n_perm, dtype=np.int64)
    dperm2all = np.empty((n_perm, n), dtype=np.float64)
    dperm2all[0] = rows(0)
    nearest = dperm2all[0].copy()
    selected = np.zeros(n, dtype=bool)
    selected[0] = True
    for k in range(1, n_perm):
        i = np.argmax(nearest)
        if selected[i]:
            i = np.argmax(np.where(selected, -np.inf, nearest))
        selected[i] = True
        idx_perm[k] = i
        dperm2all[k] = rows(i)
        np.minimum(nearest, dperm2all[k], out=nearest)
    return idx_perm, float(np.max(nearest)), dperm2all


def _diagrams(bars, maxdim):
    rows = [[] for _ in range(maxdim + 1)]
    for dim, birth, death in bars:
        rows[dim].append((birth, death))
    return [np.array(dim_rows, dtype=np.float64).reshape(-1, 2) for dim_rows in rows]


def _h1_cocycles(bars, records, coeff):
    """Class spaces follow interval order, with each basis in index order."""
    intervals = [(birth, death) for dim, birth, death in bars if dim == 1]
    result = []
    for interval, record in zip(intervals, records):
        _, _, _, birth, death, _, _, terms, _, _ = record
        if interval != (birth, math.inf if death is None else death):
            raise RuntimeError("H1 class records do not match the H1 bars")
        result.append(_ripser_rows(terms, coeff))
    if len(intervals) != len(records):
        raise RuntimeError("H1 class records do not match the H1 bars")
    return result


def _ripser_rows(terms, coeff):
    """Write holos terms in ripser.py orientation, larger vertex first.

    Reversing an edge negates its coefficient.
    """
    rows = [(v, u, (coeff - coefficient) % coeff) for u, v, coefficient in terms]
    return np.array(rows, dtype=np.int64).reshape(-1, 3)
