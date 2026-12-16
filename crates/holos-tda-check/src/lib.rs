#![forbid(unsafe_code)]
#![warn(missing_docs)]

//! Independent replay of holos proof artifacts.
//!
//! The crate does not depend on `holos-tda`. It shares the mathematical
//! specification and byte formats with the producer. Public functions
//! reconstruct each declared claim from a bounded envelope.
//!
//! The checker does not certify a producer algorithm in a proof assistant.
//! SHA-256 digests detect content changes. They do not authenticate a producer.
//! The checker does not read collapse artifacts. `holos verify-collapse`
//! checks them with the producer verifier.

mod bipersistence;
mod circular;
mod cohomology;
mod explicit;
mod finite_field;
mod linear;
mod persistent_class;
mod persistent_coordinate;
mod proof;
mod replay;

pub use bipersistence::{
    BipersistenceProofLimits, VerifiedBipersistence, is_bipersistence, verify_bipersistence,
    verify_bipersistence_with_source,
};
pub use circular::{
    CircularProofLimits, VerifiedCircularContinuationKind, VerifiedCircularCoordinate,
    VerifiedCircularPhases, VerifiedPhases, is_circular_coordinate, verify_circular_coordinate,
    verify_circular_coordinate_with_phases,
};
pub use explicit::{
    VerifiedExplicitPersistence, VerifiedExplicitSimplices, is_explicit_persistence,
    verify_explicit_persistence, verify_explicit_persistence_with_simplices,
};
pub use persistent_class::{
    PersistenceCycleTerm, PersistenceTriangleTerm, PersistentCocycleTerm, PersistentCriticalPair,
    PersistentSourceEdge, VerifiedPersistentClass, is_persistent_class, verify_persistent_class,
};
pub use persistent_coordinate::{
    VerifiedIntegralTerm, VerifiedPersistentCoordinate, is_persistent_coordinate,
    verify_persistent_coordinate,
};
pub use proof::{ProofBar, ProofError, ProofLimits};

pub(crate) use finite_field::{inverse_mod, is_prime};
pub(crate) use proof::Reader;

const MODULUS_LIMIT: u64 = 32_768;
