"""Independent replay of persistent H1 class artifacts."""

from collections.abc import Mapping, Set
from typing import NamedTuple, Optional

from . import _core
from ._coerce import _is_integer, _is_real, _points, _triplets, np
from .circular import _integral_lift


def verify_persistent_class(artifact, *, points=None, sparse=None):
    """Replay a persistent H1 class artifact and return an H1Witness.

    Pass the bytes from ``persistent_class_points(points)["artifact"]``
    or ``H1Witness.artifact``. Replay checks one basis class on the
    labeled graph in the artifact, using its modulus and threshold.
    A persistent coordinate artifact also checks the phases and returns
    an H1Coordinate, a subclass of H1Witness.

    To compare the graph with an external source, pass a point cloud as
    ``points`` or a pair ``(n, triplets)`` as ``sparse``. Each triplet
    gives ``(u, v, weight)`` for one unordered pair. Include isolated
    vertices in ``n`` and list each edge once, even above the threshold.
    The comparison uses exact float64 weights. A point pair whose
    distance overflows has no edge. Different point clouds can give
    the same distances.
    """
    if points is not None and sparse is not None:
        raise ValueError("supply at most one of points and sparse")
    source = None
    if points is not None:
        source = ("points", *_points(points))
    elif sparse is not None:
        try:
            n, triplets = sparse
        except (TypeError, ValueError) as error:
            raise ValueError("sparse must be a pair (n, triplets)") from error
        if not _is_integer(n) or n < 0:
            raise ValueError("n must be a nonnegative integer")
        data, count = _triplets(triplets)
        source = ("sparse", data, int(n), count)
    witness, _ = _core._verify_h1(artifact, source)
    return witness


def verify_persistent_coordinate(artifact, *, points=None, sparse=None):
    """Check a persistent H1 coordinate and its nested class proof.

    Return an H1Coordinate with one phase in turns per vertex. Each
    connected component at the representative scale has its own phase
    origin. See verify_persistent_class for the source options.
    """
    proof = verify_persistent_class(artifact, points=points, sparse=sparse)
    return _require_coordinate(proof)


def _require_coordinate(proof):
    if not isinstance(proof, _core.H1Coordinate):
        raise ValueError("expected a persistent coordinate artifact")
    return proof


def _cochain_query(terms, scale, modulus, prime, vertex_count):
    if not _is_integer(modulus) or int(modulus) != prime:
        raise ValueError("cochain modulus must match the checked prime")
    if np is not None and isinstance(terms, np.ndarray):
        _check_cochain_array(terms)
    if isinstance(terms, (str, bytes, bytearray, Mapping)):
        raise TypeError("expected an iterable of cochain rows")
    if not _is_real(scale):
        raise ValueError("cochain scale must be a real number")
    return float(scale), (_cochain_row(row, prime, vertex_count) for row in terms)


def _check_cochain_array(terms):
    if terms.ndim != 2 or terms.shape[1] != 3:
        raise ValueError("cochain terms must have shape (m, 3)")
    if terms.dtype.kind not in "iu" or np.ma.isMaskedArray(terms):
        raise ValueError("cochain terms must be an unmasked integer array")


def _cochain_row(row, prime, vertex_count):
    if isinstance(row, (str, bytes, bytearray, Mapping, Set)):
        raise TypeError("each cochain row must contain three ordered integers")
    if np is not None and np.ma.isMaskedArray(row):
        raise ValueError("masked cochain rows are not supported")
    try:
        u, v, k = row
    except (TypeError, ValueError) as error:
        raise ValueError("expected a cochain row (u, v, coefficient)") from error
    if not all(_is_integer(value) for value in (u, v, k)):
        raise TypeError("each cochain row must contain three integers")
    u, v = int(u), int(v)
    if not (0 <= u < vertex_count and 0 <= v < vertex_count):
        raise ValueError("cochain vertices must be valid source indices")
    return u, v, int(k) % prime


class _Sample(NamedTuple):
    bars: "np.ndarray"
    threshold: Optional[float]
    modulus: int
    source: Optional[tuple]


class H1Interval(NamedTuple):
    """One distinct H1 endpoint pair and its multiplicity in a diagram.

    space_index is the pair's zero-based position, ordered by birth then
    death.
    """

    space_index: int
    birth: float
    death: float
    multiplicity: int

    @property
    def basis_indices(self):
        """Return range(multiplicity) for the corresponding basis choices."""
        return range(self.multiplicity)


def _check_keep_source(value):
    if not isinstance(value, bool):
        raise TypeError("keep_source must be a boolean")


def _basis_index(index, multiplicity):
    if index is None:
        if multiplicity != 1:
            raise ValueError(
                f"this H1 interval has multiplicity {multiplicity}. "
                "Set basis_index to select a basis class."
            )
        return 0
    if not _is_integer(index) or not 0 <= index < multiplicity:
        raise ValueError(
            f"basis_index must be an integer from 0 through {multiplicity - 1}"
        )
    return int(index)


def _diagram_interval(bars, row):
    if not _is_integer(row) or not 0 <= row < len(bars):
        raise IndexError("row must be a nonnegative index in this diagram")
    dim, birth, death = bars[int(row)]
    if dim != 1:
        raise ValueError("the selected row must be an H1 interval")
    # A space contains all copies of an interval, in (birth, death) order.
    h1 = bars[bars[:, 0] == 1, 1:]
    intervals, counts = np.unique(h1, axis=0, return_counts=True)
    index = int(np.flatnonzero((intervals == (birth, death)).all(axis=1))[0])
    return H1Interval(index, float(birth), float(death), int(counts[index]))


def _h1_witness(
    sample, row, basis_index, artifact, *, coordinate=False, integral_lift=None
):
    if sample.source is None:
        raise ValueError("checking an H1 row requires keep_source=True")
    interval = _diagram_interval(sample.bars, row)
    basis = _basis_index(basis_index, interval.multiplicity)
    kind, data, n, count = sample.source
    source = (kind, bytes(data), n, count)
    if artifact is None:
        if coordinate and sample.modulus == 2 and integral_lift is None:
            raise ValueError(
                "modulus 2 requires integral_lift. For automatic lifting, "
                "compute the diagram with an odd prime such as modulus=47."
            )
        artifact = _core._build_h1(
            source, sample.threshold, sample.modulus, (interval.space_index, basis),
            coordinate, _integral_lift(integral_lift),
        )
    elif integral_lift is not None:
        raise ValueError("a coordinate artifact already contains its integral lift")
    witness, radius = _core._verify_h1(artifact, source)
    _match_diagram(witness, sample, radius, interval, basis)
    return _require_coordinate(witness) if coordinate else witness


def _match_diagram(witness, sample, radius, interval, basis):
    # With no explicit cutoff, only point clouds use an enclosing radius.
    cutoff = radius if sample.threshold is None else sample.threshold
    if witness.threshold != cutoff:
        raise ValueError("artifact threshold differs from the diagram threshold")
    if witness.modulus != sample.modulus:
        raise ValueError("artifact modulus differs from the diagram modulus")
    if witness.interval != (interval.birth, interval.death):
        raise ValueError("artifact interval differs from the selected H1 interval")
    if witness.multiplicity != interval.multiplicity:
        raise ValueError("artifact multiplicity differs from the H1 interval multiplicity")
    if witness.basis_index != basis:
        raise ValueError("artifact basis index differs from basis_index")
