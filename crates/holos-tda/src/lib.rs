#![forbid(unsafe_code)]
#![warn(missing_docs)]

//! Vietoris-Rips persistent homology and finite H1 degree-Rips modules over a
//! prime field.
//!
//! The scalar engine uses implicit persistent cohomology. Its tie-breaking and
//! output conventions match Ripser. The degree-Rips path constructs every node
//! and cover map on a declared finite grid.

pub(crate) mod adjacency;
/// Finite multicritical bifiltrations and exact degree-Rips construction.
pub mod bifiltration;
/// Exact finite H1 modules over degree-Rips parameter grids.
pub mod bipersistence;
/// Wire format for checked finite degree-Rips bipersistence modules.
pub mod bipersistence_artifact;
#[cfg(test)]
mod bit_keys;
pub(crate) mod budget;
/// Algebraic reduction certificates.
pub mod certificate;
/// Checked circular coordinates and conservative continuation.
pub mod circular;
/// Wire format for checked circular coordinates and continuation.
pub mod circular_artifact;
/// Stable H1 classes and cocycle validation.
pub mod classes;
/// The `holos` CLI as a library function (shared with the Python bindings).
/// Requires the default `cli` feature.
#[cfg(feature = "cli")]
pub mod cli;
/// Canonical cohomology and exact relations in any bounded dimension.
pub mod cohomology;
pub mod collapse;
pub(crate) mod combinadic;
/// Exact class-space correspondences across persistence updates.
pub mod correspondence;
/// Homology representative cycles for H1 bars.
pub mod cycles;
/// Distance-matrix construction and storage.
pub mod distances;
/// Proof-carrying persistence for explicit scalar filtered complexes.
pub mod explicit_certificate;
/// Vertex-biconnected factorization of sparse flag filtrations.
pub mod factorization;
pub(crate) mod field;
/// Explicit filtered simplicial complexes and filtration grades.
pub mod filtration;
pub(crate) mod graded_certificate;
/// File formats and diagram output.
pub mod io;
mod linear;
/// Brute-force reference implementation used by the test gates.
pub mod oracle;
pub(crate) mod parallel;
/// Source-bound persistent H1 class and cycle artifacts.
pub mod persistent_class_artifact;
/// Harmonic coordinates bound to persistent H1 class artifacts.
pub mod persistent_coordinate_artifact;
pub(crate) mod reduce;
pub mod sensitivity;
pub(crate) mod simplex;
pub(crate) mod solver;
mod union_find;
mod wire;

pub use bifiltration::{
    BifiltrationLimits, BifiltrationSlice, Bigrade, BirthAntichain, DegreeRipsBifiltration,
    DegreeRipsParams, MulticriticalBifiltration, MulticriticalSimplex,
};
pub use bipersistence::{
    BipersistenceLimits, BipersistenceMap, BipersistenceMapColumn, BipersistenceModule,
    BipersistenceNode, BipersistenceRectangle, BipersistenceRegion, BipersistenceTerm,
    CircularCoordinateFamily, CircularCoordinateFamilyEntry, CircularCoordinateFamilyStatus,
    ClassExtension, ClassExtensionKind, ClassExtensionRegion, CohomologyClassAtlas,
};
pub use bipersistence_artifact::{
    BipersistenceArtifact, BipersistenceArtifactLimits, BipersistenceArtifactSummary,
    BipersistenceRectangleClaim, BipersistenceRegionClaim,
};
pub use certificate::{
    CertificateError, CertificateLimits, CertificateTerm, ChangeColumn, ReductionCertificate,
};
pub use circular::{
    CircularClassTerm, CircularCoordinate, CircularCoordinateContinuation,
    CircularCoordinateParams, IntegralCocycleTerm, circular_coordinate,
    circular_coordinate_for_class, circular_coordinate_with_integral_lift,
    cocycle_from_ripser_terms, continue_circular_coordinate,
};
pub use circular_artifact::{
    CircularArtifactError, CircularArtifactSummary, CircularCoordinateArtifact,
};
pub use classes::{
    BasisClassId, Cocycle, CocycleTerm, CriticalPair, CriticalSimplex, ExplainedDiagram,
    IntervalGroupId, PersistentClass, PersistentClassProvenance, PersistentClassSpace,
    lift_h1_classes, rips_persistence_with_classes_sparse,
};
pub use cohomology::{
    CochainTerm, CohomologyClass, CohomologyClassId, CohomologyContinuation,
    CohomologyContinuationKind, CohomologyLimits, CohomologyMapColumn, CohomologyMapTerm,
    CohomologyRelation, CohomologyRelationTerm, CohomologyRelationVector, CohomologyRestriction,
    CohomologySpace, CohomologySpaceId, CohomologySubspace, CohomologySubspaceGenerator,
    CohomologySubspaceTerm, cohomology_continuation, cohomology_relation, cohomology_restriction,
    cohomology_space,
};
pub use combinadic::max_vertices;
pub use correspondence::{
    ClassCorrespondence, CorrespondenceTerm, CorrespondenceVector, class_correspondences,
};
pub use cycles::{
    CycleDiagram, CycleTerm, HomologyCycle, rips_cycles, rips_cycles_sparse,
    rips_cycles_with_classes, rips_cycles_with_classes_sparse,
};
pub use distances::{
    DistanceMatrix, PointCloudGraph, PointCloudParams, PointCloudStats, PointCloudStrategy,
    SparseDistanceMatrix,
};
pub use explicit_certificate::ExplicitReductionCertificate;
pub use filtration::{
    ComplexLimits, CoordinateProjection, FilteredSimplex, FilteredSimplicialComplex,
    FiltrationError, FiltrationGrade, FlagComplexParams, LinearFiltrationGrade, ProductGrade,
    ScalarGrade, ScalarProjection,
};
pub use persistent_class_artifact::{
    PersistenceCycleTerm, PersistenceTriangleTerm, PersistentClassArtifact,
};
pub use persistent_coordinate_artifact::{
    PersistentCoordinateArtifact, PersistentCoordinateArtifactError,
    PersistentCoordinateArtifactSummary,
};
pub use sensitivity::{
    DirectionalBar, EdgeBar, EdgeDiagram, rips_directional_sparse, rips_edge_pairs,
    rips_edge_pairs_sparse,
};

/// Short git commit hash recorded at build time ("unknown" outside a repo).
pub const GIT_HASH: &str = env!("HOLOS_GIT_HASH");
/// Crate version.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");
/// Cargo build profile recorded at build time.
pub const BUILD_PROFILE: &str = env!("HOLOS_BUILD_PROFILE");

mod scalar;

pub use scalar::{
    Bar, DenseStorage, Diagram, Engine, Error, GraphFactorization, Result, RipsParams,
    rips_persistence, rips_persistence_flat_points, rips_persistence_sparse,
    rips_persistence_with_classes,
};
