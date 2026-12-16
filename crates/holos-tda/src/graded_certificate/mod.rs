//! Reduction machinery for explicit filtered complexes.
//!
//! Orders the simplices of a filtered complex, reduces each boundary matrix
//! over a prime field, and checks the resulting `D V = R` columns.

mod complex;
mod reduction;

pub(crate) use complex::GradedComplex;
pub(crate) use reduction::{check_all, reduce_all_dimensions};
