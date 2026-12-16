"""Vietoris-Rips persistent homology over a prime field.

Diagrams use rows of dimension, birth, and death, sorted in that order.
Essential classes have ``death == math.inf``. Use ``rips_points_batch`` for
NumPy features and ``holos_tda.torch`` for differentiable diagrams.
"""

from holos_tda._core import GIT_HASH, H1Coordinate, H1Witness, __version__

from .batch import DiagramBatch, rips_lifetimes, rips_points_batch
from .circular import (
    circular_condensed,
    circular_condensed_class,
    circular_coordinates,
    circular_coordinates_class,
    circular_points,
    circular_points_class,
    circular_sparse,
    circular_sparse_class,
)
from .cli import main
from .cohomology import cohomology_relation, cohomology_space
from .cycles import rips_cycles, rips_cycles_sparse
from .explicit import compile_explicit_persistence
from .persistent import (
    persistent_circular_condensed,
    persistent_circular_points,
    persistent_circular_square,
    persistent_circular_sparse,
    persistent_class_condensed,
    persistent_class_points,
    persistent_class_square,
    persistent_class_sparse,
)
from .ripser_compat import ripser
from .witness import (
    H1Interval,
    verify_persistent_class,
    verify_persistent_coordinate,
)
from .rips import (
    max_vertices,
    rips_condensed,
    rips_condensed_classes,
    rips_points,
    rips_points_classes,
    rips_sparse,
    rips_sparse_classes,
)
from .motion import rips_directional_points
from .sensitivity import DirectionalBar, rips_directional_sparse

__all__ = [
    "DiagramBatch",
    "H1Coordinate",
    "H1Interval",
    "H1Witness",
    "verify_persistent_class",
    "verify_persistent_coordinate",
    "DirectionalBar",
    "GIT_HASH",
    "__version__",
    "circular_condensed",
    "circular_condensed_class",
    "circular_coordinates",
    "circular_coordinates_class",
    "circular_points",
    "circular_points_class",
    "circular_sparse",
    "circular_sparse_class",
    "cohomology_relation",
    "cohomology_space",
    "compile_explicit_persistence",
    "main",
    "max_vertices",
    "persistent_circular_condensed",
    "persistent_circular_points",
    "persistent_circular_square",
    "persistent_circular_sparse",
    "persistent_class_condensed",
    "persistent_class_points",
    "persistent_class_square",
    "persistent_class_sparse",
    "ripser",
    "rips_condensed",
    "rips_condensed_classes",
    "rips_cycles",
    "rips_cycles_sparse",
    "rips_directional_points",
    "rips_directional_sparse",
    "rips_lifetimes",
    "rips_points",
    "rips_points_batch",
    "rips_points_classes",
    "rips_sparse",
    "rips_sparse_classes",
]
