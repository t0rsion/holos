mod execution;
pub(crate) mod h0;
mod model;
pub(crate) mod points;
pub(crate) mod prefix;
mod routing;
pub(crate) mod small_h1;

#[cfg(test)]
mod tests;

pub(crate) use execution::collapse_and_explain;
#[cfg(feature = "cli")]
pub(crate) use execution::{collapse_and_solve, solve_clipped};
pub use execution::{
    rips_persistence, rips_persistence_flat_points, rips_persistence_sparse,
    rips_persistence_with_classes,
};
pub use model::{
    Bar, DenseStorage, Diagram, Engine, Error, GraphFactorization, Result, RipsParams,
};
