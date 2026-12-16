//! Filtered edge collapse for flag filtrations.
//!
//! The collapse removes edges that are dominated at every scale from their
//! birth to the terminal level. That is the filtration-wide multi-witness
//! criterion of Boissonnat and Pritam. The flag filtration of the reduced
//! graph has the same persistence diagram as the input, in every dimension. Each
//! removal is recorded in a replayable [`CollapseCertificate`] that the
//! independent checker in [`verify`] can validate.
//!
//! [`collapse_dense`] and [`collapse_sparse`] run the serial schedule:
//! passes over the edges with immediate deletion. They write an algorithm
//! version 1 certificate. The output is deterministic given the vertex
//! labeling. No reduced graph is canonical: a relabeling can move the
//! surviving set, while the barcode does not change.

mod bitmap;
mod domination;
mod execution;
mod model;
mod preparation;
#[cfg(test)]
mod tests;
pub mod verify;
/// Collapse certificates and their reduced graphs.
pub mod wire;

pub(crate) use execution::collapse_serial_in;
pub use execution::{collapse_dense, collapse_sparse};

pub use model::{CollapseCertificate, CollapseStats, CollapsedRips, RemovalStep};
