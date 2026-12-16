"""Source-bound persistent H1 class and selected-coordinate artifacts."""

from . import _core
from ._coerce import (
    _condensed,
    _cutoff,
    _integer,
    _n_jobs,
    _persistent_class_input,
    _points,
    _real,
    _square,
    _triplets,
)
from .circular import _integral_lift
from .records import _class_record


def _critical_pair(raw):
    birth_vertices, birth_value, death = raw
    return {
        "birth": {"vertices": birth_vertices, "value": birth_value},
        "death": (
            None
            if death is None
            else {"vertices": death[0], "value": death[1]}
        ),
    }


def _witness_cycle(raw):
    return [
        {"u": u, "v": v, "coefficient": coefficient}
        for u, v, coefficient in raw
    ]


def _witness_chain(raw):
    return [
        {"vertices": vertices, "coefficient": coefficient}
        for vertices, coefficient in raw
    ]


def _persistent_result(raw):
    (
        artifact,
        threshold,
        persistent_class,
        critical_pair,
        cycle,
        bounding_chain,
        coordinate,
    ) = raw
    result = {
        "artifact": bytes(artifact),
        "threshold": threshold,
        "class": _class_record(persistent_class),
        "critical_pair": _critical_pair(critical_pair),
        "cycle": _witness_cycle(cycle),
        "bounding_chain": _witness_chain(bounding_chain),
    }
    if coordinate is not None:
        result["coordinate"] = _selected_coordinate_record(coordinate)
    return result


def _selected_coordinate_record(raw):
    (
        phase,
        field_multiplier,
        divisibility,
        energy,
        max_residual,
        relative_residual,
        iterations,
        integral,
        potential,
        tolerance,
    ) = raw
    return {
        "phase": phase,
        "field_multiplier": field_multiplier,
        "divisibility": divisibility,
        "energy": energy,
        "max_residual": max_residual,
        "relative_residual": relative_residual,
        "iterations": iterations,
        "integral": integral,
        "potential": potential,
        "tolerance": tolerance,
    }


def _selection(modulus, space_index, basis_index, persistent_class):
    space_index = _integer(space_index, "space_index")
    basis_index = _integer(basis_index, "basis_index")
    if persistent_class is not None:
        if space_index or basis_index:
            raise ValueError(
                "persistent_class requires space_index and basis_index to be zero"
            )
        persistent_class = _persistent_class_input(persistent_class)
    return {
        "modulus": None if modulus is None else _integer(modulus, "modulus"),
        "space_index": space_index,
        "basis_index": basis_index,
        "persistent_class": persistent_class,
    }


def _class_artifact(
    source, max_dim, threshold, modulus, space_index, basis_index,
    persistent_class, threads=1,
):
    raw = _core.persistent_class_artifact(
        *source,
        _integer(max_dim, "max_dim"),
        _cutoff(threshold),
        threads=threads,
        **_selection(modulus, space_index, basis_index, persistent_class),
    )
    return _persistent_result(raw)


def _coordinate_artifact(
    source,
    max_dim,
    threshold,
    modulus,
    tolerance,
    max_iterations,
    space_index,
    basis_index,
    integral_lift,
    persistent_class,
    threads=1,
):
    raw = _core.persistent_coordinate_artifact(
        *source,
        _integer(max_dim, "max_dim"),
        _cutoff(threshold),
        tolerance=_real(tolerance, "tolerance"),
        max_iterations=_integer(max_iterations, "max_iterations"),
        threads=threads,
        integral_lift=_integral_lift(integral_lift),
        **_selection(modulus, space_index, basis_index, persistent_class),
    )
    return _persistent_result(raw)


def persistent_class_sparse(
    n,
    triplets,
    max_dim=1,
    threshold=None,
    modulus=None,
    n_jobs=1,
    space_index=0,
    basis_index=0,
    *,
    persistent_class=None,
):
    """Build a source-bound persistent H1 class artifact on sparse input.

    ``space_index`` selects a class space in interval order. ``basis_index``
    selects a vector in its canonical basis. Indexed selection defaults to
    modulus 2.

    With a ``persistent_class`` record from ``rips_sparse_classes``, use the
    same threshold and leave both indices at zero. The record supplies the
    modulus. An explicit modulus must match it.
    """
    threads = _n_jobs(n_jobs)
    buf, count = _triplets(triplets)
    return _class_artifact(
        ("sparse", buf, _integer(n, "n"), count),
        max_dim, threshold, modulus, space_index, basis_index,
        persistent_class, threads=threads,
    )


def persistent_class_condensed(
    data,
    max_dim=1,
    threshold=None,
    modulus=None,
    space_index=0,
    basis_index=0,
    *,
    persistent_class=None,
):
    """Build a source-bound persistent class artifact from ``pdist`` data.

    With a ``persistent_class`` record from ``rips_condensed_classes``, use the
    same threshold and leave both indices at zero. The modulus defaults to
    the record's modulus or 2 for indexed selection.
    """
    buf, count = _condensed(data)
    return _class_artifact(
        ("condensed", buf, 0, count),
        max_dim, threshold, modulus, space_index, basis_index, persistent_class,
    )


def persistent_class_points(
    points,
    max_dim=1,
    threshold=None,
    modulus=None,
    n_jobs=1,
    space_index=0,
    basis_index=0,
    *,
    persistent_class=None,
):
    """Build an artifact from all finite pairwise Euclidean distances.

    With a ``persistent_class`` record from ``rips_points_classes``, use the
    same threshold and leave both indices at zero. The modulus defaults to
    the record's modulus or 2 for indexed selection.
    """
    threads = _n_jobs(n_jobs)
    buf, n, d = _points(points)
    return _class_artifact(
        ("points", buf, n, d),
        max_dim, threshold, modulus, space_index, basis_index,
        persistent_class, threads=threads,
    )


def persistent_class_square(
    distances,
    max_dim=1,
    threshold=None,
    modulus=None,
    space_index=0,
    basis_index=0,
    *,
    persistent_class=None,
):
    """Build an artifact from a symmetric square distance matrix.

    ``persistent_class`` accepts a record from ``rips_condensed_classes``
    for the same distances and threshold. Leave both indices at zero with
    a record. The modulus defaults to the record's modulus or 2 for indexed
    selection.
    """
    buf, n = _square(distances)
    return _class_artifact(
        ("square", buf, n, 0),
        max_dim, threshold, modulus, space_index, basis_index, persistent_class,
    )


def persistent_circular_sparse(
    n,
    triplets,
    max_dim=1,
    threshold=None,
    modulus=None,
    tolerance=1e-10,
    max_iterations=10_000,
    space_index=0,
    basis_index=0,
    integral_lift=None,
    *,
    persistent_class=None,
):
    """Build a selected persistent circular coordinate on sparse input.

    Indexed selection defaults to modulus 47. With a ``persistent_class``
    record from ``rips_sparse_classes``, use the same threshold and leave
    both indices at zero. An explicit modulus must match the record.
    Modulus 2 requires an ``integral_lift`` of integer edge rows.
    """
    buf, count = _triplets(triplets)
    return _coordinate_artifact(
        ("sparse", buf, _integer(n, "n"), count),
        max_dim, threshold, modulus, tolerance, max_iterations,
        space_index, basis_index, integral_lift, persistent_class,
    )


def persistent_circular_condensed(
    data,
    max_dim=1,
    threshold=None,
    modulus=None,
    tolerance=1e-10,
    max_iterations=10_000,
    space_index=0,
    basis_index=0,
    integral_lift=None,
    *,
    persistent_class=None,
):
    """Build a selected persistent circular coordinate from ``pdist`` data.

    With a ``persistent_class`` record from ``rips_condensed_classes``, use the
    same threshold and leave both indices at zero. The modulus defaults to
    the record's modulus or 47 for indexed selection. Modulus 2 requires
    an ``integral_lift``.
    """
    buf, count = _condensed(data)
    return _coordinate_artifact(
        ("condensed", buf, 0, count),
        max_dim, threshold, modulus, tolerance, max_iterations,
        space_index, basis_index, integral_lift, persistent_class,
    )


def persistent_circular_points(
    points,
    max_dim=1,
    threshold=None,
    modulus=None,
    tolerance=1e-10,
    max_iterations=10_000,
    n_jobs=1,
    space_index=0,
    basis_index=0,
    integral_lift=None,
    *,
    persistent_class=None,
):
    """Build a coordinate from all finite pairwise Euclidean distances.

    With a ``persistent_class`` record from ``rips_points_classes``, use the
    same threshold and leave both indices at zero. The modulus defaults to
    the record's modulus or 47 for indexed selection. Modulus 2 requires
    an ``integral_lift``.
    """
    threads = _n_jobs(n_jobs)
    buf, n, d = _points(points)
    return _coordinate_artifact(
        ("points", buf, n, d),
        max_dim, threshold, modulus, tolerance, max_iterations,
        space_index, basis_index, integral_lift, persistent_class, threads=threads,
    )


def persistent_circular_square(
    distances,
    max_dim=1,
    threshold=None,
    modulus=None,
    tolerance=1e-10,
    max_iterations=10_000,
    space_index=0,
    basis_index=0,
    integral_lift=None,
    *,
    persistent_class=None,
):
    """Build a coordinate from a symmetric square distance matrix.

    ``persistent_class`` accepts a record from ``rips_condensed_classes``
    for the same distances and threshold. Leave both indices at zero with
    a record. The modulus defaults to the record's modulus or 47 for indexed
    selection. Modulus 2 requires an ``integral_lift``.
    """
    buf, n = _square(distances)
    return _coordinate_artifact(
        ("square", buf, n, 0),
        max_dim, threshold, modulus, tolerance, max_iterations,
        space_index, basis_index, integral_lift, persistent_class,
    )
