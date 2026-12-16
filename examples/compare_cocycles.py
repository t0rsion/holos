"""Compare Ripser cocycles with a checked H1 class on two loops."""

from itertools import combinations

import numpy as np
from ripser import ripser

import holos_tda as h

P = 47


def distances():
    """Two squares share vertex 0. Vertex 7 completes a triangle on edge (0, 1)."""
    d = np.full((8, 8), 8.0)
    np.fill_diagonal(d, 0)
    for weight, path in (
        (4, [0, 1, 2, 3, 0]),
        (5, [0, 4, 5, 6, 0]),
        (6, [0, 7, 1]),
        (7, [0, 5]),
    ):
        for u, v in zip(path, path[1:]):
            d[u, v] = d[v, u] = weight
    return d


def pairing(rows, cycle):
    """Evaluate the oriented rows on the checked birth cycle."""
    z = {(u, v): c for u, v, c in cycle}
    return sum(int(k) * (z.get((u, v), 0) - z.get((v, u), 0)) for u, v, k in rows) % P


def checked_loops():
    """Match the distinct intervals, then verify the first class on the source."""
    d = distances()
    source = len(d), [(i, j, d[i, j]) for i, j in combinations(range(len(d)), 2)]
    result = ripser(d, distance_matrix=True, maxdim=1, coeff=P, do_cocycles=True)
    bars = h.rips_sparse(*source, modulus=P)
    intervals = sorted((b, e) for dim, b, e in bars if dim == 1)
    ripser_bars = list(map(tuple, result["dgms"][1]))
    if intervals != sorted(ripser_bars) or intervals != [(4, 8), (5, 7)]:
        raise ValueError("Expected the same two H1 intervals in both diagrams.")
    print(f"Both diagrams have H1 intervals {intervals} modulo {P}.")

    artifact = h.persistent_class_sparse(*source, modulus=P, space_index=0)["artifact"]
    checked = h.verify_persistent_class(artifact, sparse=source)
    if checked.interval != intervals[0] or checked.modulus != P:
        raise ValueError("Expected a witness for the first interval in the same field.")
    raw = result["cocycles"][1][ripser_bars.index(checked.interval)]
    other = result["cocycles"][1][ripser_bars.index(intervals[1])]
    return checked, raw, other


def main():
    checked, raw, other = checked_loops()
    a = pairing(raw, checked.cycle)
    if not a:
        raise ValueError("The Ripser cocycle vanishes on the first birth cycle.")

    # At scale 6, a unit potential at vertex 7 adds one to both incoming edges.
    shifted = np.vstack((raw, [0, 7, 1], [1, 7, 1]))
    broken = np.vstack((raw, [0, 7, 1]))
    mixed = np.vstack((raw, other))
    print("rows                 scale  cycle  factor")
    for name, rows, scale, period, expected in (
        ("raw", raw, 6, a, a),
        ("reversed", raw[:, [1, 0, 2]], 6, -a % P, -a % P),
        ("vertex potential", shifted, 6, a, a),
        ("one edge changed", broken, 6, a, None),
        ("both loops", mixed, 6, a, None),
        ("both loops", mixed, 4, a, a),
    ):
        factor = checked.restricted_cochain_factor(rows, scale=scale, modulus=P)
        value = pairing(rows, checked.cycle)
        print(f"{name:20} {scale:5} {value:6} {str(factor):>7}")
        if factor != expected or value != period:
            raise ValueError(f"Unexpected comparison for {name} at scale {scale}.")


if __name__ == "__main__":
    main()
