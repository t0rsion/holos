from __future__ import annotations

import os
from array import array
from itertools import chain
from math import isfinite, isnan
from numbers import Integral, Real

try:
    import numpy as np
except ImportError:
    np = None

from .records import _CLASS_SOURCE_SCHEMA


_VERTEX_BIRTHS = (
    "nonzero diagonal entries are vertex births, which holos does not support"
)


def _is_integer(value):
    # NumPy registers timedelta64 as an Integral.
    if np is not None and isinstance(value, np.generic):
        return value.dtype.kind in "iu"
    return isinstance(value, Integral) and not isinstance(value, bool)


def _is_real(value):
    if np is not None and isinstance(value, np.generic):
        return value.dtype.kind in "iuf"
    return isinstance(value, Real) and not isinstance(value, bool)


def _integer(value, field):
    if not _is_integer(value):
        raise ValueError(f"{field} must be an integer")
    return int(value)


def _row_integer(value, field):
    # A table can store vertex labels and distances in one floating dtype.
    if type(value) is int:
        return value
    if _is_real(value) and isfinite(value) and int(value) == value:
        return int(value)
    raise ValueError(f"{field} must be an integer")



def _real(value, field):
    if not _is_real(value):
        raise ValueError(f"{field} must be a real number")
    return float(value)


def _cutoff(threshold):
    if threshold is None:
        return None
    if not _is_real(threshold):
        raise ValueError("threshold must be a nonnegative real number")
    return float(threshold)


def _rips_options(max_dim, threshold, modulus, n_jobs, *, dim_name="max_dim"):
    if not _is_integer(max_dim) or max_dim < 0:
        raise ValueError(f"{dim_name} must be a nonnegative integer")
    if not _is_integer(modulus) or not 2 <= modulus < 32768:
        raise ValueError("modulus must be a prime below 32768")
    return int(max_dim), _cutoff(threshold), int(modulus), _n_jobs(n_jobs)


def _n_jobs(n_jobs):
    if not _is_integer(n_jobs):
        raise ValueError("n_jobs must be -1 or a positive integer")
    jobs = int(n_jobs)
    if jobs == -1:
        return _usable_cpus()
    if jobs < 1:
        raise ValueError("n_jobs must be -1 or a positive integer")
    return jobs


def _usable_cpus():
    # The affinity mask honors taskset and container CPU sets; os.cpu_count()
    # reports every CPU of the machine.
    try:
        return max(1, len(os.sched_getaffinity(0)))
    except AttributeError:
        return max(1, os.cpu_count() or 1)


def _points(points):
    if np is not None:
        return _points_numpy(points)
    return _points_python(points)


def _points_numpy(points):
    message = "points must be a two-dimensional array"
    seq = _matrix_rows(points, message)
    if isinstance(seq, (list, tuple)) and len(seq) == 0:
        return b"", 0, 0
    arr = _point_array(seq, message)
    return arr.tobytes(), *arr.shape


def _point_array(points, message):
    arr = _float64_array(points, message)
    if arr.ndim != 2:
        raise ValueError(message)
    if len(arr) and arr.shape[1] == 0:
        raise ValueError("points must have at least one coordinate")
    return arr


def _points_python(points):
    rows = _nested_rows(points, "points must be a two-dimensional array")
    if not rows:
        return b"", 0, 0
    d = len(rows[0])
    if d == 0 or any(len(row) != d for row in rows):
        raise ValueError("points must have consistent positive dimensions")
    buf = array("d", chain.from_iterable(rows))
    return buf.tobytes(), len(rows), d


def _condensed(data):
    return _float_vector(data, "condensed distances")


def _float_cell(value, message, dimensions=0):
    # A generator can refill the same scalar buffer on its next step.
    if np is not None and type(value) not in (float, int):
        if isinstance(value, np.generic) and value.dtype.kind in "biuf":
            return float(value)
        cell = _float64_array(value, message, dimensions)
        if cell.ndim:
            raise ValueError(message)
        return cell.item()
    try:
        return float(value)
    except (TypeError, ValueError) as error:
        raise ValueError(message) from error


def _float_vector(data, name):
    message = f"{name} must be a one-dimensional array"
    if isinstance(data, (str, bytes, bytearray)):
        raise ValueError(message)
    if np is not None and isinstance(data, (np.ndarray, list, tuple)):
        arr = _float64_array(data, message)
        if arr.ndim != 1:
            raise ValueError(message)
        return arr.tobytes(), int(arr.shape[0])
    try:
        buf = array("d", (_float_cell(value, message, 1) for value in data))
    except TypeError as error:
        raise ValueError(message) from error
    return buf.tobytes(), len(buf)


def _square(matrix, message="distances must be a square matrix", size=None):
    if np is not None:
        arr = _square_array(matrix, message, size)
        return arr.tobytes(), int(arr.shape[0])
    rows = _square_python_rows(matrix, message, size)
    buf = array("d", chain.from_iterable(rows))
    return buf.tobytes(), len(rows)


def _condensed_from_square(
    matrix, message="distances must be a square matrix", size=None
):
    if np is not None:
        arr = _square_array(matrix, message, size)
        _check_square_distances(arr)
        upper = _upper_triangle(arr)
        return (upper.tobytes(), len(upper)), len(arr)
    rows = _square_python_rows(matrix, message, size)
    upper = array("d")
    for i, row in enumerate(rows):
        if row[i] != 0:
            raise ValueError(f"entry ({i}, {i}) is {row[i]}. {_VERTEX_BIRTHS}")
        for j in range(i + 1, len(rows)):
            if isnan(row[j]) or isnan(rows[j][i]):
                raise ValueError(f"NaN distance between vertices {i} and {j}")
            if row[j] != rows[j][i]:
                raise _symmetry_error(i, j)
            upper.append(row[j])
    return (upper.tobytes(), len(upper)), len(rows)


def _check_square_distances(matrix):
    if matrix.ndim != 2 or matrix.shape[0] != matrix.shape[1]:
        raise ValueError("a distance matrix must be square")
    nonzero = np.flatnonzero(matrix.diagonal())
    if nonzero.size:
        i = nonzero[0]
        raise ValueError(f"entry ({i}, {i}) is {matrix[i, i]}. {_VERTEX_BIRTHS}")
    # Compare blocks of rows to bound the temporary Boolean array. A
    # mismatch below the diagonal already occurred in an earlier row.
    n = len(matrix)
    rows = max(1, (1 << 18) // max(1, n))
    for start in range(0, n, rows):
        end = start + rows
        mismatch = matrix[start:end, start:] != matrix[start:, start:end].T
        if mismatch.any():
            row, column = divmod(int(mismatch.argmax()), n - start)
            i, j = start + row, start + column
            if np.isnan(matrix[i, j]) or np.isnan(matrix[j, i]):
                raise ValueError(f"NaN distance between vertices {i} and {j}")
            raise _symmetry_error(i, j)


def _symmetry_error(i, j):
    return ValueError(
        f"distance matrix is not symmetric at ({i}, {j}) and ({j}, {i})"
    )


def _upper_triangle(matrix):
    """Pack the strict upper triangle in row order."""
    n = len(matrix)
    upper = np.empty(n * (n - 1) // 2, dtype=matrix.dtype)
    offset = 0
    for i in range(n - 1):
        row = matrix[i, i + 1 :]
        end = offset + len(row)
        upper[offset:end] = row
        offset = end
    return upper


def _square_array(matrix, message, size):
    seq = _matrix_rows(matrix, message)
    if isinstance(seq, (list, tuple)) and len(seq) == 0:
        if size not in (None, 0):
            raise ValueError(message)
        return np.zeros((0, 0), dtype=np.float64)
    arr = _float64_array(seq, message)
    expected = int(arr.shape[0]) if arr.ndim == 2 and size is None else size
    if arr.ndim != 2 or arr.shape != (expected, expected):
        raise ValueError(message)
    return arr


def _square_python_rows(matrix, message, size):
    rows = _nested_rows(matrix, message)
    expected = len(rows) if size is None else size
    if len(rows) != expected or any(len(row) != expected for row in rows):
        raise ValueError(message)
    return rows


def _matrix_rows(value, message):
    if isinstance(value, (np.ndarray, list, tuple)):
        return value
    # An iterator can refill the same row buffer on every step.
    return _nested_rows(value, message)


def _check_numpy_values(value, dimensions=2):
    # Conversion to float64 drops masks and can discard imaginary parts.
    if isinstance(value, bytearray):
        raise ValueError("expected numeric rows")
    if isinstance(value, (list, tuple)):
        _check_items(value, dimensions)
        return
    if not isinstance(value, (np.ndarray, np.generic)):
        if not isinstance(value, memoryview) and not hasattr(value, "__array__"):
            return
        value = np.asarray(value)
    _check_array_values(value, dimensions)


def _check_array_values(value, dimensions):
    if np.ma.is_masked(value):
        raise ValueError("masked entries are not supported")
    if value.dtype.kind in "cMm":
        raise ValueError("coordinates and distances must be real")
    if dimensions == 0 and value.ndim:
        raise ValueError("coordinates and distances must be scalars")
    if value.dtype.kind == "O":
        _check_items(value.flat, dimensions)


def _check_items(items, dimensions):
    if dimensions == 0:
        raise ValueError("coordinates and distances must be scalars")
    for item in items:
        if not isinstance(item, float) and not isinstance(item, int):
            _check_numpy_values(item, dimensions - 1)


def _float64_array(value, message, dimensions=2):
    _check_numpy_values(value, dimensions)
    try:
        return np.asarray(value, dtype=np.float64)
    except (TypeError, ValueError) as error:
        raise ValueError(message) from error


def _numeric_rows(value):
    if isinstance(value, (str, bytes, bytearray)):
        raise ValueError("expected numeric rows")
    for row in value:
        if isinstance(row, (str, bytes, bytearray)):
            raise ValueError("expected numeric rows")
        yield row


def _nested_rows(value, message):
    try:
        return [[_float_cell(v, message) for v in row] for row in _numeric_rows(value)]
    except TypeError as error:
        raise ValueError(message) from error


def _triplet_row(row, index):
    # Unpacking the row can refill a cell even on the final length check.
    for k, value in enumerate(row):
        if np is not None and type(value) not in (float, int):
            _check_numpy_values(value, 0)
        if k < 2:
            yield _row_integer(value, f"triplet {index} vertex {'uv'[k]}")
        elif k == 2:
            yield float(value)
        else:
            raise ValueError("expected three fields per triplet")


def _triplets(triplets):
    if np is not None and isinstance(triplets, np.ndarray):
        return _triplets_numpy(triplets)
    rows = array("q")
    cols = array("q")
    vals = array("d")
    try:
        for index, row in enumerate(_numeric_rows(triplets)):
            i, j, distance = _triplet_row(row, index)
            rows.append(i)
            cols.append(j)
            vals.append(distance)
    except (TypeError, ValueError, OverflowError) as error:
        raise ValueError(
            f"triplets must be an iterable of (u, v, distance) entries. {error}"
        ) from error
    return b"".join((rows, cols, vals)), len(vals)


def _triplets_numpy(triplets):
    if triplets.ndim != 2 or triplets.shape[1] != 3:
        raise ValueError("triplets must have shape (m, 3)")
    _check_numpy_values(triplets)
    if triplets.dtype.kind not in "iuf":
        return _triplets(triplets.tolist())
    labels = triplets[:, :2].T
    with np.errstate(invalid="ignore"):
        packed = np.ascontiguousarray(labels, dtype=np.int64)
    invalid = labels != packed
    if invalid.any():
        field, index = divmod(int(invalid.argmax()), len(triplets))
        raise ValueError(f"triplet {index} vertex {'uv'[field]} must be an integer")

    return _pack_triplet_columns(*packed, triplets[:, 2]), len(triplets)


def _pack_triplet_columns(rows, cols, weights):
    return b"".join((
        np.ascontiguousarray(rows, dtype=np.int64),
        np.ascontiguousarray(cols, dtype=np.int64),
        np.ascontiguousarray(weights, dtype=np.float64),
    ))


def _cocycle(cocycle):
    return [
        (
            _row_integer(u, f"cocycle row {i} vertex u"),
            _row_integer(v, f"cocycle row {i} vertex v"),
            _row_integer(coefficient, f"cocycle row {i} coefficient"),
        )
        for i, (u, v, coefficient) in enumerate(_numeric_rows(cocycle))
    ]


def _class_values(record):
    death = record["death"]
    return (
        _real(record["birth"], "birth"),
        None if death is None else _real(death, "death"),
        _integer(record["modulus"], "modulus"),
        _real(record["scale"], "scale"),
    )


def _persistent_class_input(persistent_class):
    """Convert a scalar class record into the checked core representation."""
    try:
        source = persistent_class["provenance"]
        schema = source["schema"]
        values = _class_values(persistent_class)
        provenance = _class_values(source)
        essential = persistent_class["essential"]
        dim, birth, death = source["interval"]
        interval = (
            _integer(dim, "dimension"),
            _real(birth, "birth"),
            None if death is None else _real(death, "death"),
        )
        identifiers = (
            persistent_class["group_id"],
            persistent_class["id"],
            _integer(persistent_class["basis_index"], "basis_index"),
            source["active_graph_digest"],
            source["class_digest"],
        )
        terms = _cocycle(persistent_class["terms"])
    except (KeyError, TypeError, ValueError, OverflowError) as error:
        raise ValueError(
            "persistent_class must be a scalar class record with provenance"
        ) from error

    if not isinstance(schema, str) or schema != _CLASS_SOURCE_SCHEMA:
        raise ValueError("persistent class provenance schema is not supported")
    if essential is not (values[1] is None):
        raise ValueError("persistent class essential flag disagrees with its death")
    _validate_persistent_class_identifiers(identifiers)
    _validate_persistent_class_interval(interval, values, provenance)
    return (*values, terms, identifiers, provenance)


def _validate_persistent_class_identifiers(identifiers):
    group_id, class_id, _, digest, class_digest = identifiers
    if not all(isinstance(value, str) for value in (group_id, class_id, digest)):
        raise ValueError(  # noqa: TRY004
            "persistent class identifiers must be hexadecimal strings"
        )
    if not isinstance(class_digest, str):
        raise ValueError(  # noqa: TRY004
            "persistent class identity digest must be hexadecimal"
        )


def _validate_persistent_class_interval(interval, fields, provenance):
    birth, death, modulus, scale = fields
    if death is not None and not isfinite(death):
        raise ValueError("persistent class death must be finite or None")
    (
        provenance_birth,
        provenance_death,
        provenance_modulus,
        provenance_scale,
    ) = provenance
    if (
        interval != (1, birth, death)
        or provenance_birth != birth
        or provenance_death != death
    ):
        raise ValueError("persistent class interval differs from its provenance")
    if provenance_modulus != modulus:
        raise ValueError("persistent class field differs from its provenance")
    if provenance_scale != scale:
        raise ValueError("persistent class scale differs from its provenance")
