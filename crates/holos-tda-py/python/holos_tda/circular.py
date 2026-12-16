from . import _core
from ._coerce import (
    _cocycle,
    _condensed,
    _condensed_from_square,
    _integer,
    _is_integer,
    _n_jobs,
    _persistent_class_input,
    _points,
    _real,
    _triplets,
)


_INTEGRAL_COEFFICIENT_LIMIT = 1 << 31


def _integral_lift(rows):
    """Validate and normalize an optional integer cocycle lift."""
    if rows is None:
        return None
    try:
        rows = iter(rows)
    except TypeError as error:
        raise TypeError(
            "integral_lift must be an iterable of (u, v, coefficient) rows"
        ) from error
    result = [_integral_lift_row(row, index) for index, row in enumerate(rows)]
    if not result:
        raise ValueError("integral_lift must contain at least one row")
    _validate_integral_lift_order(result)
    return result


def _integral_lift_argument(rows, modulus, other):
    result = _integral_lift(rows)
    if result is not None and other is not None and _integer(modulus, "modulus") == 2:
        raise ValueError(
            "modulus 2 continuation is unsupported with a supplied lift; "
            "continuation uses automatic lifting on the other graph, which "
            "requires an odd prime"
        )
    return result


def _integral_lift_row(row, index):
    u, v, coefficient = _integral_lift_values(row, index)
    _validate_integral_lift_edge(u, v, index)
    _validate_integral_lift_coefficient(coefficient, index)
    return u, v, coefficient


def _integral_lift_values(row, index):
    if isinstance(row, (str, bytes, bytearray)):
        raise TypeError(f"integral_lift row {index} must contain three integer values")
    try:
        values = tuple(row)
    except TypeError as error:
        raise TypeError(
            f"integral_lift row {index} must contain three integer values"
        ) from error
    if len(values) != 3:
        raise ValueError(f"integral_lift row {index} must contain three values")
    if not all(_is_integer(value) for value in values):
        raise TypeError(f"integral_lift row {index} must contain three integer values")
    return tuple(int(value) for value in values)


def _validate_integral_lift_edge(u, v, index):
    if not 0 <= u < v:
        raise ValueError(f"integral_lift row {index} must satisfy 0 <= u < v")


def _validate_integral_lift_coefficient(coefficient, index):
    if coefficient == 0 or abs(coefficient) > _INTEGRAL_COEFFICIENT_LIMIT:
        raise ValueError(
            f"integral_lift row {index} coefficient must be nonzero and at most 2^31"
        )


def _validate_integral_lift_order(rows):
    if any(rows[i - 1][:2] >= rows[i][:2] for i in range(1, len(rows))):
        raise ValueError("integral_lift rows must be in ascending edge order")


def _circular_coordinate_record(raw):
    (
        phase,
        multiplier,
        divisibility,
        energy,
        relative_residual,
        iterations,
        class_coordinates,
    ) = raw
    return {
        "phase": phase,
        "field_multiplier": multiplier,
        "divisibility": divisibility,
        "energy": energy,
        "relative_residual": relative_residual,
        "iterations": iterations,
        "class": [
            {"basis_index": index, "coefficient": coefficient}
            for index, coefficient in class_coordinates
        ],
    }


def _circular_result(raw):
    artifact, coordinate, status, ambiguity_rank, continued = raw
    return {
        "artifact": bytes(artifact),
        "coordinate": _circular_coordinate_record(coordinate),
        "continuation": status,
        "ambiguity_rank": ambiguity_rank,
        "continued_coordinate": (
            None if continued is None else _circular_coordinate_record(continued)
        ),
    }


def _optional_triplets(other_triplets):
    if other_triplets is None:
        return None, 0
    return _triplets(other_triplets)


def _optional_points(other):
    if other is None:
        return None, 0, 0
    return _points(other)


def _condensed_source(data):
    buf, count = data
    return buf, 0, count


def _optional_condensed(other):
    if other is None:
        return None, 0, 0
    return _condensed_source(_condensed(other))


def _square_condensed_inputs(distances, other):
    data, size = _condensed_from_square(distances)
    if other is None:
        return _condensed_source(data), (None, 0, 0)
    other_data, _ = _condensed_from_square(
        other, "other must have the same square shape as distances", size
    )
    return _condensed_source(data), _condensed_source(other_data)


def _circular_rows_result(
    source,
    data,
    cocycle,
    scale,
    modulus,
    tolerance,
    max_iterations,
    other,
    integral,
    n_jobs=1,
):
    raw = _core.circular_from_rows(
        source,
        *data,
        cocycle,
        _real(scale, "scale"),
        _integer(modulus, "modulus"),
        _real(tolerance, "tolerance"),
        _integer(max_iterations, "max_iterations"),
        _n_jobs(n_jobs),
        *other,
        integral,
    )
    return _circular_result(raw)


def _circular_class_result(
    source, data, persistent_class, tolerance, max_iterations, other, integral,
    n_jobs=1,
):
    raw = _core.circular_from_class(
        source,
        *data,
        persistent_class,
        _real(tolerance, "tolerance"),
        _integer(max_iterations, "max_iterations"),
        _n_jobs(n_jobs),
        *other,
        integral,
    )
    return _circular_result(raw)


def circular_sparse(
    n,
    triplets,
    cocycle,
    scale,
    modulus=47,
    tolerance=1e-10,
    max_iterations=10_000,
    other_triplets=None,
    integral_lift=None,
):
    """Build a checked circular coordinate on a sparse Rips graph.

    ``cocycle`` accepts Ripser-shaped ``(u, v, coefficient)`` rows.
    Automatic lifting requires an odd prime. ``other_triplets`` asks for
    conservative continuation through the common active subcomplex.
    ``integral_lift`` supplies checked integer rows when centered lifting is
    unavailable, including for modulus 2. Continuation still uses automatic
    lifting on the other graph.
    """
    integral = _integral_lift_argument(integral_lift, modulus, other_triplets)
    buf, count = _triplets(triplets)
    other_buf, other_count = _optional_triplets(other_triplets)
    n = _integer(n, "n")
    return _circular_rows_result(
        "sparse", (buf, n, count),
        _cocycle(cocycle),
        scale, modulus, tolerance, max_iterations,
        (other_buf, n, other_count), integral,
    )


def circular_sparse_class(
    n,
    triplets,
    persistent_class,
    tolerance=1e-10,
    max_iterations=10_000,
    other_triplets=None,
    integral_lift=None,
):
    """Build a checked circular coordinate from a sparse Rips class record.

    The record must come from ``rips_sparse_classes``. Its provenance binds the
    active labeled graph, interval, field, representative scale, and class
    identity. ``integral_lift`` supplies checked integer rows when the record
    uses modulus 2 or centered lifting does not find a lift. Continuation
    still uses automatic lifting on the other graph.
    """
    persistent_class = _persistent_class_input(persistent_class)
    integral = _integral_lift_argument(
        integral_lift, persistent_class[2], other_triplets
    )
    buf, count = _triplets(triplets)
    other_buf, other_count = _optional_triplets(other_triplets)
    n = _integer(n, "n")
    return _circular_class_result(
        "sparse", (buf, n, count),
        persistent_class, tolerance, max_iterations,
        (other_buf, n, other_count), integral,
    )


def circular_condensed(
    data,
    cocycle,
    scale,
    modulus=47,
    tolerance=1e-10,
    max_iterations=10_000,
    other=None,
    integral_lift=None,
):
    """Build a checked coordinate from SciPy ``pdist``-ordered distances.

    ``integral_lift`` supplies checked integer rows when centered lifting is
    unavailable, including for modulus 2. Continuation still uses automatic
    lifting on the other graph.
    """
    integral = _integral_lift_argument(integral_lift, modulus, other)
    return _circular_rows_result(
        "condensed", _condensed_source(_condensed(data)),
        _cocycle(cocycle),
        scale, modulus, tolerance, max_iterations,
        _optional_condensed(other), integral,
    )


def circular_condensed_class(
    data,
    persistent_class,
    tolerance=1e-10,
    max_iterations=10_000,
    other=None,
    integral_lift=None,
):
    """Build a checked circular coordinate from a condensed Rips class record.

    The record must come from ``rips_condensed_classes``. Its provenance binds
    the active labeled graph, interval, field, representative scale, and class
    identity. ``integral_lift`` supplies checked integer rows when the record
    uses modulus 2 or centered lifting does not find a lift. Continuation
    still uses automatic lifting on the other graph.
    """
    persistent_class = _persistent_class_input(persistent_class)
    integral = _integral_lift_argument(
        integral_lift, persistent_class[2], other
    )
    return _circular_class_result(
        "condensed", _condensed_source(_condensed(data)),
        persistent_class, tolerance, max_iterations,
        _optional_condensed(other), integral,
    )


def circular_coordinates(
    distances,
    cocycle,
    scale,
    modulus=47,
    tolerance=1e-10,
    max_iterations=10_000,
    other=None,
    integral_lift=None,
):
    """Build a checked coordinate from a square distance matrix.

    This accepts the same H1 cocycle rows returned by
    ``ripser(..., coeff=modulus, do_cocycles=True)``. The matrix and cocycle
    must use the same vertex labels. ``integral_lift`` supplies checked
    integer rows when centered lifting is unavailable, including for modulus
    2. Continuation still uses automatic lifting on the other graph.
    """
    integral = _integral_lift_argument(integral_lift, modulus, other)
    condensed, other_condensed = _square_condensed_inputs(distances, other)
    return _circular_rows_result(
        "condensed", condensed,
        _cocycle(cocycle),
        scale, modulus, tolerance, max_iterations,
        other_condensed, integral,
    )


def circular_coordinates_class(
    distances,
    persistent_class,
    tolerance=1e-10,
    max_iterations=10_000,
    other=None,
    integral_lift=None,
):
    """Build a checked circular coordinate from a square-distance class record.

    The record must come from ``rips_points_classes`` or
    ``rips_condensed_classes``. Its provenance binds the active labeled graph,
    interval, field, representative scale, and class identity.
    ``integral_lift`` supplies checked integer rows when the record uses
    modulus 2 or centered lifting does not find a lift. Continuation still
    uses automatic lifting on the other graph.
    """
    persistent_class = _persistent_class_input(persistent_class)
    integral = _integral_lift_argument(integral_lift, persistent_class[2], other)
    condensed, other_condensed = _square_condensed_inputs(distances, other)
    return _circular_class_result(
        "condensed", condensed,
        persistent_class, tolerance, max_iterations,
        other_condensed, integral,
    )


def circular_points(
    points,
    cocycle,
    scale,
    modulus=47,
    tolerance=1e-10,
    max_iterations=10_000,
    n_jobs=1,
    other=None,
    integral_lift=None,
):
    """Build a checked coordinate on an exact threshold graph of points.

    ``integral_lift`` supplies checked integer rows when centered lifting is
    unavailable, including for modulus 2. Continuation still uses automatic
    lifting on the other graph.
    """
    integral = _integral_lift_argument(integral_lift, modulus, other)
    data = _points(points)
    other_data = _optional_points(other)
    return _circular_rows_result(
        "points", data,
        _cocycle(cocycle),
        scale, modulus, tolerance, max_iterations,
        other_data, integral, n_jobs=n_jobs,
    )


def circular_points_class(
    points,
    persistent_class,
    tolerance=1e-10,
    max_iterations=10_000,
    n_jobs=1,
    other=None,
    integral_lift=None,
):
    """Build a checked circular coordinate from a point-cloud class record.

    The record must come from ``rips_points_classes``. Its provenance binds the
    active labeled graph, interval, field, representative scale, and class
    identity. ``integral_lift`` supplies checked integer rows when the record
    uses modulus 2 or centered lifting does not find a lift. Continuation
    still uses automatic lifting on the other graph.
    """
    persistent_class = _persistent_class_input(persistent_class)
    integral = _integral_lift_argument(
        integral_lift, persistent_class[2], other
    )
    return _circular_class_result(
        "points", _points(points),
        persistent_class, tolerance, max_iterations,
        _optional_points(other), integral, n_jobs=n_jobs,
    )
