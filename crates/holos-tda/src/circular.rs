//! Checked circular coordinates from canonical fixed-scale H1 classes.
//!
//! The harmonic construction follows the circular-coordinate method of de
//! Silva, Morozov, and Vejdemo-Johansson. Automatic lifting tests centered
//! integral representatives for a bounded set of nonzero scalar multiples
//! of the input field class. An error means none of those representatives is
//! closed. It does not prove that no integral lift exists.

mod api;
mod harmonic;
mod lift;
mod model;
#[cfg(test)]
mod tests;

#[cfg(feature = "cli")]
pub(crate) use api::oriented_ripser_terms;
pub(crate) use api::{
    CircularCoordinateFailure, checked_class, checked_harmonic_edges,
    circular_coordinate_with_failure_stage, continuation_topology, continue_with_space,
    selected_coordinate, validate_params,
};
pub use api::{
    circular_coordinate, circular_coordinate_for_class, circular_coordinate_with_integral_lift,
    cocycle_from_ripser_terms, continue_circular_coordinate,
};
pub(crate) use lift::active_edges;
pub(crate) use model::SelectedCircularCoordinate;
pub use model::{
    CircularClassTerm, CircularCoordinate, CircularCoordinateContinuation,
    CircularCoordinateParams, IntegralCocycleTerm,
};
