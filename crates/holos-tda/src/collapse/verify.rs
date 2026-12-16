//! Independent checker for [`crate::collapse::CollapseCertificate`].
//!
//! The checker re-derives the thresholded input and replays every
//! recorded removal. It shares no sweep, scheduling, or witness-selection
//! code with the collapser. It is slow by design: its job is to catch a
//! wrong collapse.
//!
//! The checker validates algorithm version 1 certificates (the serial
//! schedule): each step is checked against the graph left by the steps
//! before it. Other algorithm versions are rejected as unknown.
//!
//! A passing certificate establishes:
//!
//! - Header consistency: vertex count, requested threshold, terminal
//!   level, and input and output edge counts all match the input, the
//!   output matrix, and each other.
//! - Replay safety: each step removes a live edge with the recorded
//!   value. At every critical value of the current replay graph the active
//!   witness apex satisfies the domination inequalities. Every witness
//!   segment starts at an independently recomputed critical value at or
//!   below the terminal level. Every segment is therefore the active
//!   segment at its own start, and no segment escapes the apex check.
//! - Witness-rule fidelity: the segments are exactly what the frozen
//!   selection rule produces on the current replay graph. A kept apex
//!   still dominates. A new segment opens only where the previous apex
//!   stopped dominating, and its apex is the first dominating vertex of
//!   the candidate set in increasing vertex order.
//! - Schedule order: passes are 1-based. Pass numbers never decrease or
//!   skip. Steps inside a pass follow the frozen edge order: value
//!   descending, ties by ascending combinadic index of the endpoint pair.
//! - Output and fixed point: after the last step the live edges equal the
//!   output matrix bit for bit, and no live edge is still removable.
//!
//! The checker does not certify that a run followed the production
//! scheduling policy. A passing certificate proves a fixed-point result,
//! which may reach that result through a different safe trace. Only a full
//! production re-run establishes the canonical production trace.

mod input;
mod model;
mod replay;
mod validate;
mod witness;

#[cfg(test)]
mod tests;

pub use input::{verify_dense, verify_dense_artifact, verify_sparse, verify_sparse_artifact};
pub use model::VerifyError;
