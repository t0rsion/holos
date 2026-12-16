from . import _core
from ._coerce import _integer, _real, _row_integer


def compile_explicit_persistence(simplices, max_dim=1, modulus=2):
    """Certify persistence for an explicit scalar filtered complex.

    Each simplex is ``(vertices, grade)``. List every nonempty face exactly
    once. The artifact records checked ``D V = R`` factorizations through
    boundary dimension ``max_dim + 1``.
    """
    max_dim = _integer(max_dim, "max_dim")
    modulus = _integer(modulus, "modulus")
    simplices = [
        (
            [_row_integer(vertex, f"simplex {index} vertex label") for vertex in vertices],
            _real(grade, "grade"),
        )
        for index, (vertices, grade) in enumerate(simplices)
    ]
    artifact, bars, simplex_counts, column_counts = _core.compile_explicit_persistence(
        simplices, max_dim, modulus
    )
    return {
        "artifact": bytes(artifact),
        "bars": bars,
        "simplex_counts": simplex_counts,
        "column_counts": column_counts,
    }
