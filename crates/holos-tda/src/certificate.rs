//! Algebraic certificates for exact H0 and H1 persistence.
//!
//! The producer reduces explicit edge and triangle boundary matrices and
//! records their sparse change-of-basis columns. The checker does not call
//! the holos persistence solver. It reconstructs each original boundary,
//! checks the declared change of basis, requires distinct reduced pivots,
//! and derives the diagram from the checked columns.

mod build;
mod cycles;
mod model;
pub(crate) mod reduction;
mod stream;
mod verify;

#[cfg(test)]
mod tests;

pub(crate) use cycles::build_cycle_witness;
#[cfg(test)]
pub(crate) use cycles::cycle_witness_from_certificate;
pub use model::{
    CertificateError, CertificateLimits, CertificateTerm, ChangeColumn, ReductionCertificate,
};
pub(crate) use verify::ProductScratch;
