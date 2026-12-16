from . import _core
from ._coerce import _integer, _real, _triplets


def cohomology_space(n, triplets, dimension, scale, modulus=2):
    """Compute a canonical fixed-scale cohomology basis.

    Terms use ``([v0, ..., vq], coefficient)`` on oriented simplices.
    The space is defined in any bounded dimension, including H0.
    """
    n = _integer(n, "n")
    dimension = _integer(dimension, "dimension")
    scale = _real(scale, "scale")
    modulus = _integer(modulus, "modulus")
    identifier, simplex_counts, basis = _core.fixed_cohomology(
        n, *_triplets(triplets), dimension, scale, modulus
    )
    return {
        "id": identifier,
        "dimension": dimension,
        "scale": scale,
        "modulus": modulus,
        "rank": len(basis),
        "simplex_counts": simplex_counts,
        "basis": [
            {"id": class_id, "basis_index": index, "terms": terms}
            for index, (class_id, terms) in enumerate(basis)
        ],
    }


def cohomology_relation(n, old_triplets, new_triplets, dimension, scale, modulus=2):
    """Relate two cohomology spaces on their common active subcomplex."""
    n = _integer(n, "n")
    dimension = _integer(dimension, "dimension")
    scale = _real(scale, "scale")
    modulus = _integer(modulus, "modulus")
    values = _core.relate_fixed_cohomology(
        n, *_triplets(old_triplets), *_triplets(new_triplets), dimension, scale, modulus
    )
    return {
        "old_rank": values[0],
        "new_rank": values[1],
        "old_image_rank": values[2],
        "new_image_rank": values[3],
        "old_kernel_rank": values[4],
        "new_kernel_rank": values[5],
        "relation_rank": values[6],
        "isomorphism": values[7],
        "basis": [{"old": old, "new": new} for old, new in values[8]],
    }
