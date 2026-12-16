//! Distance-matrix storage and exact point-cloud graph construction.

#[cfg(feature = "cli")]
pub(crate) mod clipped;
mod cofacet;
mod construction;
mod matrix;
mod point_cloud;
mod sparse;
mod triangles;

#[cfg(test)]
mod tests;

pub use matrix::DistanceMatrix;
pub(crate) use matrix::LowerTriangle;
pub use point_cloud::{PointCloudGraph, PointCloudParams, PointCloudStats, PointCloudStrategy};
pub use sparse::SparseDistanceMatrix;

pub(crate) use cofacet::{Cofacet, Distances};
pub(crate) use construction::{
    FlatPoints, euclidean, pair_count, point_slice, validate_graph_params,
};
#[cfg(feature = "cli")]
pub(crate) use construction::{condensed_size, validate_condensed};
#[cfg(test)]
pub(crate) use matrix::SQUARE_BUILDS;
pub(crate) use point_cloud::forest_deaths;
#[cfg(feature = "cli")]
pub(crate) use point_cloud::point_radius;
pub(crate) use sparse::validate_triplet;
pub(crate) use triangles::{intersect_by_key, triangles, upper_neighbors};
