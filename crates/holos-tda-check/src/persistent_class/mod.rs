//! Independent verification of one `HOLOSPC` persistent H1 class artifact.

mod factor;
mod model;
mod source;
mod verify;
mod wire;

#[cfg(test)]
mod tests;

pub use crate::proof::PersistentSourceEdge;
pub use model::{
    PersistenceCycleTerm, PersistenceTriangleTerm, PersistentCocycleTerm, PersistentCriticalPair,
    VerifiedPersistentClass,
};
pub use verify::{is_persistent_class, verify_persistent_class};
