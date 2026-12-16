"""Explicit boundary reduction for graphs small enough to enumerate all cliques.

The last two fields of each bar index the original edge rows. None marks a
constant H0 birth or an infinite death. Equal (weight, velocity) labels share
one filtration level. Edge indices inside a tie depend on the simplex order.
"""

from itertools import combinations
from math import inf, isfinite
from typing import NamedTuple, Optional


class Bar(NamedTuple):
    dim: int
    birth: float
    death: float
    birth_velocity: float
    death_velocity: Optional[float]
    birth_edge: Optional[int]
    death_edge: Optional[int]


def _edges(n, rows, cutoff):
    graph = {}
    seen = set()
    for i, row in enumerate(rows):
        u, v, weight, speed = (*row, 0.0) if len(row) == 3 else row
        a, b = sorted((u, v))
        assert 0 <= a < b < n and (a, b) not in seen
        seen.add((a, b))
        label = (float(weight), float(speed))
        assert all(map(isfinite, label)) and label >= (0.0, 0.0)
        if label <= (cutoff, 0.0):
            graph[a, b] = (*label, i)
    return graph


def _order(simplex):
    return tuple(-v for v in reversed(simplex))


def _simplices(n, graph, max_dim):
    levels = {(v,): (0.0, 0.0, None) for v in range(n)}
    for size in range(2, max_dim + 3):
        for simplex in combinations(range(n), size):
            pairs = list(combinations(simplex, 2))
            if all(pair in graph for pair in pairs):
                last = max(pairs, key=lambda e: (graph[e][:2], _order(e)))
                levels[simplex] = graph[last]
    return levels


def _boundary(simplex, positions, p):
    if len(simplex) == 1:
        return {}
    return {
        positions[simplex[:i] + simplex[i + 1 :]]: (-1) ** i % p
        for i in range(len(simplex))
    }


def _reduce(column, pivots, p):
    while column:
        low = max(column)
        if low not in pivots:
            pivots[low] = column
            return low
        other = pivots[low]
        factor = column[low] * pow(other[low], -1, p)
        for i, coefficient in other.items():
            column[i] = (column.get(i, 0) - factor * coefficient) % p
            if not column[i]:
                del column[i]
    return None


def _bars(levels, max_dim, p):
    simplices = sorted(levels, key=lambda s: (levels[s][:2], len(s), _order(s)))
    positions = {s: i for i, s in enumerate(simplices)}
    pivots = {}
    deaths = {}
    for i, simplex in enumerate(simplices):
        low = _reduce(_boundary(simplex, positions, p), pivots, p)
        if low is None:
            deaths[i] = (inf, None, None)
        else:
            deaths[low] = levels[simplex]

    for i, death in deaths.items():
        simplex = simplices[i]
        dim = len(simplex) - 1
        birth = levels[simplex]
        if dim <= max_dim and birth[:2] < death[:2]:
            yield Bar(dim, birth[0], death[0], birth[1], death[1], birth[2], death[2])


def oracle(n, edges, *, max_dim=1, modulus=2, threshold=None):
    """Return the bars for sufficiently small positive time.

    At a fixed cutoff, an edge on the cutoff with positive velocity leaves
    immediately. In this case the result can differ from the diagram at zero.
    """
    assert 0 <= max_dim <= 2 and n >= 0
    p = int(modulus)
    cutoff = inf if threshold is None else threshold
    assert cutoff >= 0
    levels = _simplices(n, _edges(n, edges, cutoff), max_dim)
    return sorted(
        _bars(levels, max_dim, p),
        key=lambda b: (b.dim, b.birth, b.birth_velocity, b.death, b.death_velocity),
    )
