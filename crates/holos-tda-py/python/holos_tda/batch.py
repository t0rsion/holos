"""Packed diagrams and fixed-width features for batches of point clouds."""

from dataclasses import dataclass, field
from io import BytesIO
from sys import maxsize
from typing import Optional

from . import _core
from ._coerce import _check_numpy_values, _is_integer, _points, _rips_options, np
from .witness import (
    H1Interval,
    _Sample,
    _check_keep_source,
    _diagram_interval,
    _h1_witness,
)


def _rectangular(clouds):
    if isinstance(clouds, np.ndarray) and clouds.ndim != 3:
        raise ValueError("expected a batch of shape (samples, points, coordinates)")
    return type(clouds) in (np.ndarray, np.memmap) and clouds.size and clouds.dtype.kind in "biuf"


def _pack_clouds(clouds):
    if _rectangular(clouds):
        # One transfer for a rectangular numeric array. Check masked arrays,
        # objects, and empty shapes one cloud at a time.
        data = clouds.astype(np.float64, copy=False)
        return [(data.tobytes(), *data.shape[1:])]
    return list(_packed_samples(clouds))


def _packed_samples(clouds):
    try:
        samples = iter(clouds)
    except TypeError as error:
        raise ValueError("expected an iterable of point clouds") from error
    for i, points in enumerate(samples):
        try:
            yield _points(points)
        except (ValueError, TypeError, OverflowError) as error:
            raise ValueError(f"cloud {i}: {error}") from error


def _check_dim(dim, maximum):
    if not _is_integer(dim) or not 0 <= dim <= maximum:
        raise ValueError(f"dim must be an integer from 0 through {maximum}")


def _scales(scales):
    _check_numpy_values(scales)
    # NumPy promotes booleans to numbers in mixed lists.
    if isinstance(scales, (list, tuple)) and any(
        isinstance(t, (bool, np.bool_)) for t in scales
    ):
        raise ValueError("scales must be real numbers")
    values = np.asarray(scales)
    if values.ndim != 1 or values.dtype.kind not in "iuf":
        raise ValueError("scales must be a vector of real numbers")
    values = values.astype(np.float64, copy=False)
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError("scales must be finite and nonnegative")
    return values


def _check_width(k):
    if not _is_integer(k) or k < 1:
        raise ValueError("k must be a positive integer")
    if int(k) > maxsize // 8:
        raise OverflowError("k is too large for a row of float64 values")


# Keep each block large enough for the workers to share.
_BLOCK_ROWS = 4096
_BLOCK_BYTES = 256 << 10


def _cloud_blocks(clouds, workers, row_bytes=0):
    if _rectangular(clouds):
        count = len(clouds)
        rows = _BLOCK_BYTES // (8 * clouds[0].size)
        step = min(_BLOCK_ROWS, max(workers, rows))
        return count, (_pack_clouds(clouds[i:i + step]) for i in range(0, count, step))
    count = len(clouds) if type(clouds) in (list, tuple, np.ndarray) else None
    return count, _ragged_blocks(clouds, workers, row_bytes if count is None else 0)


def _ragged_blocks(clouds, workers, row_bytes):
    packed = []
    size = 0
    try:
        for sample in _packed_samples(clouds):
            packed.append(sample)
            size += len(sample[0]) + row_bytes
            if len(packed) >= _BLOCK_ROWS or (len(packed) >= workers and size >= _BLOCK_BYTES):
                yield packed
                packed = []
                size = 0
    except Exception:
        # Check preceding clouds before reporting a read or conversion error.
        if packed:
            yield packed
        raise
    if packed:
        yield packed


def _retain(blocks, saved):
    for block in blocks:
        saved.extend(block)
        yield block


def rips_lifetimes(clouds, k, *, dim=1, threshold=None, modulus=2, n_jobs=1):
    """Return the k longest finite lifetimes in dimension dim per point cloud.

    Each row of the float64 array lists lifetimes in descending order,
    with zeros for missing entries. Bars that survive the cutoff do not
    contribute. Requires NumPy.

    Inputs and worker limits follow rips_points_batch with max_dim=dim.
    This function copies clouds in blocks, including memory-mapped
    arrays and finite iterators. It discards each diagram after selection
    and holds the full result in memory. On an invalid cloud, it stops
    after the current block. Use rips_points_batch to trace a feature
    to its diagram row.
    """
    if np is None:
        raise ImportError("rips_lifetimes requires NumPy")
    _check_width(k)
    k = int(k)
    options = _rips_options(dim, threshold, modulus, n_jobs, dim_name="dim")
    count, blocks = _cloud_blocks(clouds, options[3], 8 * k)
    values = _core.rips_lifetimes(blocks, count, k, options)
    return np.frombuffer(values, dtype=np.float64).reshape(-1, k)


def rips_points_batch(
    clouds, *, max_dim=1, threshold=None, modulus=2, n_jobs=1, keep_source=False
):
    """Compute one persistence diagram per Euclidean point cloud.

    Pass a NumPy array of shape (samples, points, coordinates) or an iterable
    of point clouds. The clouds can differ in size and coordinate count.
    With threshold=None, each cloud uses its own enclosing radius.
    n_jobs limits workers across clouds. With multiple clouds, each
    reduction uses one worker.

    The solver reads clouds in blocks and holds all diagrams in memory.
    Leave the input array unchanged until the call returns.
    Set keep_source=True to retain each block of float64 coordinates for
    h1_witness and h1_coordinate.
    Returns a DiagramBatch in input order. Requires NumPy.
    """
    if np is None:
        raise ImportError("rips_points_batch requires NumPy")
    _check_keep_source(keep_source)
    options = _rips_options(max_dim, threshold, modulus, n_jobs)
    _, blocks = _cloud_blocks(clouds, options[3])
    packed = [] if keep_source else None
    if packed is not None:
        blocks = _retain(blocks, packed)
    # Grow the output by block and expose only the final immutable bytes.
    bars = BytesIO()
    offsets = _core.rips_points_batch(blocks, options, bars.write)
    return _point_batch(bars.getvalue(), offsets, options, packed)


def _point_batch(bars, offsets, options, packed):
    max_dim, threshold, modulus, _ = options
    return DiagramBatch(
        np.frombuffer(bars, dtype=np.float64).reshape(-1, 3),
        np.frombuffer(offsets, dtype=np.intp),
        max_dim,
        threshold,
        modulus,
        tuple(packed) if packed is not None else None,
    )


@dataclass(frozen=True, eq=False)
class DiagramBatch:
    """Canonical diagrams in two read-only NumPy arrays.

    Each row of bars holds dimension, birth, and death as float64 values.
    Offsets use np.intp. Diagram i occupies rows offsets[i] through
    offsets[i + 1] exclusive.
    Indexing the batch returns a view of those rows.
    """

    bars: "np.ndarray"
    offsets: "np.ndarray"
    max_dim: int
    threshold: Optional[float]
    modulus: int
    _packed: Optional[tuple] = field(default=None, repr=False)

    def __len__(self):
        return len(self.offsets) - 1

    def __getitem__(self, i):
        return self.bars[self._slice(i)]

    def _slice(self, i):
        if not _is_integer(i):
            raise TypeError("a diagram index must be an integer")
        i = int(i)
        if i < 0:
            i += len(self)
        if not 0 <= i < len(self):
            raise IndexError("diagram index out of range")
        return slice(int(self.offsets[i]), int(self.offsets[i + 1]))

    def _sample(self, i):
        bars = self[i]
        if self._packed is None:
            return _Sample(bars, self.threshold, self.modulus, None)
        if len(self._packed) < len(self):
            # Only rectangular blocks share a buffer. The last can be shorter.
            first, n, d = self._packed[0]
            length = n * d * 8
            block, row = divmod(int(i) % len(self), len(first) // length)
            data = memoryview(self._packed[block][0])[row * length:(row + 1) * length]
        else:
            data, n, d = self._packed[int(i)]
        return _Sample(bars, self.threshold, self.modulus, ("points", data, n, d))

    def h1_interval(self, sample, row) -> H1Interval:
        """Return the H1 interval that contains one full-diagram row.

        Rows with the same birth and death share space_index. The query
        uses the diagram and does not require keep_source=True.
        """
        return _diagram_interval(self[sample], row)

    def h1_witness(self, sample, row, *, basis_index=None, artifact=None):
        """Check one H1 interval in a batch computed with keep_source=True.

        Pass a nonnegative row in the full diagram for this sample.
        For a repeated interval, set basis_index to choose a class in its
        canonical basis. A row alone cannot distinguish these classes.

        Supply artifact bytes to replay a saved proof. Otherwise, build
        the proof before replay. Both paths check the full labeled graph.
        """
        return _h1_witness(self._sample(sample), row, basis_index, artifact)

    def h1_coordinate(
        self, sample, row, *, basis_index=None, integral_lift=None, artifact=None
    ):
        """Return checked phases for an H1 row. See h1_witness for selection.

        For automatic lifting, use an odd prime in the forward pass.
        If the search fails, or with modulus 2, pass an integer cocycle
        as (u, v, coefficient) rows in integral_lift. A saved coordinate
        artifact already contains the lift.
        """
        return _h1_witness(
            self._sample(sample), row, basis_index, artifact,
            coordinate=True, integral_lift=integral_lift,
        )

    def _intervals(self, dim, *, finite=False):
        _check_dim(dim, self.max_dim)
        mask = self.bars[:, 0] == dim
        if finite:
            mask &= np.isfinite(self.bars[:, 2])
        rows = np.flatnonzero(mask)
        return np.searchsorted(self.offsets[1:], rows, side="right"), rows

    def lifetimes(self, k, *, dim=1):
        """Return the k longest finite lifetimes per cloud, largest first.

        Rows with fewer than k finite bars end in zeros. Bars that survive
        the cutoff have infinite death and do not contribute.
        """
        cloud, rank, lengths = self._longest(k, dim, values=True)
        result = np.zeros((len(self), k))
        result[cloud, rank] = lengths
        return result

    def lifetime_rows(self, k, *, dim=1):
        """Return diagram row indices for lifetimes, with -1 for padding.

        The indices refer to each sample's full diagram. Ties follow
        diagram order.
        """
        cloud, rank, rows = self._longest(k, dim)
        result = np.full((len(self), k), -1, dtype=np.int64)
        result[cloud, rank] = rows - self.offsets[cloud]
        return result

    def _longest(self, k, dim, *, values=False):
        _check_width(k)
        cloud, rows = self._intervals(dim, finite=True)
        lengths = self.bars[rows, 2]
        lengths -= self.bars[rows, 1]
        order = np.lexsort((-lengths, cloud))
        data = lengths if values else rows
        del lengths, rows
        # Sorting within each cloud keeps the cloud column unchanged.
        rank = np.arange(len(cloud), dtype=np.intp)
        rank -= np.searchsorted(cloud, cloud)
        keep = rank < k
        return cloud[keep], rank[keep], data[order[keep]]

    def betti(self, scales, *, dim=1):
        """Count bars with birth <= scale < death at each requested scale.

        The columns follow the order of scales. Each scale must be finite,
        nonnegative, and at most the explicit threshold, if supplied.
        """
        scales = _scales(scales)
        if self.threshold is not None and (scales > self.threshold).any():
            raise ValueError("scales must not exceed the filtration threshold")
        cloud, rows = self._intervals(dim)
        birth, death = self.bars[rows, 1], self.bars[rows, 2]
        order = np.argsort(scales)
        grid = scales[order]
        changes = np.zeros((len(self), len(grid) + 1), dtype=np.int64)
        np.add.at(changes, (cloud, np.searchsorted(grid, birth)), 1)
        np.add.at(changes, (cloud, np.searchsorted(grid, death)), -1)
        np.cumsum(changes, axis=1, out=changes)
        return changes[:, np.argsort(order)]
