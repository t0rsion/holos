//! Readers for point clouds and for dense or sparse distance matrices.
//! Writers for the diagram output formats.

mod matrices;
mod points;
mod scanner;
#[cfg(test)]
mod tests;
mod window;
mod writer;

#[cfg(feature = "cli")]
pub(crate) use matrices::{LowerInput, read_lower, read_lower_rows, read_sparse_entries};
pub use matrices::{
    Triplet, parse_condensed, parse_triplets, read_lower_distance_matrix, read_sparse_matrix,
};
#[cfg(feature = "cli")]
pub(crate) use points::read_flat_point_cloud;
pub use points::{parse_point_cloud, read_point_cloud};
pub use writer::{OutputFormat, write_diagram};
