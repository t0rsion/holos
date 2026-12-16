"""Order the squared distances of points moving at constant velocities."""

from itertools import combinations
from math import inf, isfinite, isqrt, ldexp
from numbers import Rational

from ._coerce import _is_real, _points, _rips_options
from .rips import rips_condensed, rips_sparse
from .sensitivity import DirectionalBar


def _coordinates(data):
    packed, n, d = _points(data)
    values = memoryview(packed).cast("d")
    if not all(map(isfinite, values)):
        raise ValueError("points and velocities must be finite")
    return [x.as_integer_ratio() for x in values], n, d


def _grid(x, v, threshold):
    if threshold is not None and not threshold >= 0:
        raise ValueError("threshold must be nonnegative")
    if threshold == inf:
        threshold = None
    value, base = (threshold or 0.0).as_integer_ratio()
    # Every denominator divides the largest power of two.
    scale = max(base, max((q for row in (x, v) for _, q in row), default=1))
    limit = None if threshold is None else (value * (scale // base)) ** 2
    return scale, limit


def _motions(points, velocities, threshold):
    x, n, d = _coordinates(points)
    v, m, k = _coordinates(velocities)
    if (n, d) != (m, k):
        raise ValueError("velocities must have the same shape as points")
    scale, limit = _grid(x, v, threshold)
    rows = []
    for i in range(n):
        row = slice(i * d, (i + 1) * d)
        p = [a * (scale // q) for a, q in x[row]]
        u = [a * (scale // q) for a, q in v[row]]
        rows.append((p, u))
    return rows, scale * scale, limit


def _label(left, right):
    x, v = left
    y, w = right
    a = b = c = 0
    for p, q, u, z in zip(x, y, v, w):
        dx, dv = p - q, u - z
        a += dx * dx
        b += dx * dv
        c += dv * dv
    return a, b, c


def _sqrt_ratio(n, d):
    # Round sqrt(n/d) on the binary64 grid without first rounding n/d.
    if not n:
        return 0.0
    exponent = n.bit_length() - d.bit_length()
    if n << max(-exponent, 0) < d << max(exponent, 0):
        exponent -= 1
    unit = max(-1074, exponent // 2 - 52)
    n <<= max(-2 * unit, 0)
    d <<= max(2 * unit, 0)
    lo = isqrt(n // d)
    side = 4 * n - d * (2 * lo + 1) ** 2
    if side > 0 or (side == 0 and lo % 2):
        lo += 1
    if lo.bit_length() + unit > 1024:
        raise OverflowError("a finite endpoint or velocity overflows float64")
    return ldexp(lo, unit)


def _endpoint(label, square):
    a, b, c = label
    if not a:
        return 0.0, _sqrt_ratio(c, square)
    rate = _sqrt_ratio(b * b, a * square)
    return _sqrt_ratio(a, square), -rate if b < 0 else rate


def _bar(dim, i, j, levels, square):
    start = levels[int(i)]
    birth, u = _endpoint(start, square)
    if j == inf:
        return DirectionalBar(dim, birth, inf, u, None, 0)
    end = levels[int(j)]
    death, v = _endpoint(end, square)
    order = 0
    if start[0] == end[0]:
        order = 1 if start[0] == 0 or start[1] != end[1] else 2
    return DirectionalBar(dim, birth, death, u, v, order)


def _stays_above(left, right, n, d):
    a, b, c = (v - u for u, v in zip(left, right))
    if a * d * d + 2 * b * n * d + c * n * n <= 0:
        return False
    # Check the interior minimum of a convex quadratic.
    if c > 0 and b < 0 and -b * d < c * n:
        return a * c > b * b
    return True


def _step_ratio(step):
    message = "check_through must be finite and positive"
    if not _is_real(step):
        raise ValueError(message)
    try:
        if isinstance(step, Rational):
            n, d = int(step.numerator), int(step.denominator)
        else:
            n, d = step.as_integer_ratio()
    except (AttributeError, ValueError, OverflowError) as error:
        raise ValueError(message) from error
    if n <= 0:
        raise ValueError(message)
    return n, d


def _check_step(levels, cutoff, step):
    n, d = _step_ratio(step)
    for i in range(1, len(levels)):
        # Above the cutoff only entry into the graph matters.
        j = i - 1 if cutoff is None else min(i - 1, cutoff)
        if not _stays_above(levels[j], levels[i], n, d):
            raise ValueError("distance levels meet by check_through")


def _ranks(labels, limit, step):
    keys = set(labels)
    keys.add((0, 0, 0))
    if limit is not None:
        keys.add((limit, 0, 0))
    levels = sorted(keys)
    if len(levels) - 1 > 2**53:
        raise OverflowError("too many distance levels for float64 ranks")
    rank = {key: i for i, key in enumerate(levels)}
    cutoff = None
    if limit is not None:
        cutoff = rank[(limit, 0, 0)]
        if cutoff + 1 < len(levels) and levels[cutoff + 1][0] == limit:
            raise ValueError("an edge at threshold leaves the graph for positive time")
    if step is not None:
        _check_step(levels, cutoff, step)
    return levels, [rank[key] for key in labels], cutoff


def rips_directional_points(
    points, velocities, *, max_dim=1, threshold=None, modulus=2, n_jobs=1,
    check_through=None,
):
    """Compute right derivatives of Rips intervals for points + t * velocities.

    Pass two arrays of shape (points, coordinates). The calculation treats
    the finite float64 entries and threshold as exact reals. An edge on
    the threshold must stay in the graph for sufficiently small positive t.

    Each DirectionalBar gives the limiting endpoints and their right
    derivatives, rounded to float64. Use opening_order to distinguish a
    new interval from a positive lifetime that rounds to zero. Rows sort
    by dimension, then by exact birth and death at small positive times.

    Set check_through to a finite positive step to require the same order
    of distinct distance levels for 0 < t <= check_through. The check
    includes zero, the cutoff, and all admitted edges. Excluded edges
    must stay above the cutoff. A meeting raises ValueError even if it
    changes no interval. Rational steps are checked exactly. The check
    does not bound the error of a linear prediction.

    This diagnostic stores an integer triple per pair. Use it for small
    clouds outside autograd. Rounding distances before reduction, as in
    rips_points, can give a different diagram.
    """
    dim, threshold, field, jobs = _rips_options(max_dim, threshold, modulus, n_jobs)
    rows, square, limit = _motions(points, velocities, threshold)
    # Squared distances are (a + 2*b*t + c*t*t) / square. For sufficiently
    # small positive t their order is the order of (a, b, c).
    labels = [_label(x, y) for x, y in combinations(rows, 2)]
    levels, weights, cutoff = _ranks(labels, limit, check_through)
    if not rows:
        # The empty condensed array represents one vertex.
        return rips_sparse(0, [], max_dim=dim, modulus=field, n_jobs=jobs)
    bars = rips_condensed(
        weights, max_dim=dim, threshold=cutoff, modulus=field, n_jobs=jobs
    )
    return [_bar(*bar, levels, square) for bar in bars]
