//! Stable H1 classes and cocycles on the caller's graph.

mod canonical;
mod model;
mod persistence;
mod provenance;
#[cfg(test)]
mod tests;
mod validation;

pub(crate) use canonical::gauge_fixed_rows;
pub use model::{
    BasisClassId, Cocycle, CocycleTerm, CriticalPair, CriticalSimplex, ExplainedDiagram,
    IntervalGroupId, PersistentClass, PersistentClassProvenance, PersistentClassSpace,
};
pub(crate) use persistence::{classes_before_lift, explained_diagram};
pub use persistence::{lift_h1_classes, rips_persistence_with_classes_sparse};
pub use validation::validate_h1_cocycle;
