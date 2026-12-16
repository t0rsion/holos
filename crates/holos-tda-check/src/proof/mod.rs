//! Shared proof types.

mod graph;
mod model;
mod reader;

pub(crate) use graph::Graph;
pub use graph::PersistentSourceEdge;
pub use model::{ProofBar, ProofError, ProofLimits};

pub(crate) use reader::Reader;
