//! Filtered complexes and sparse algebraic reduction.

mod columns;
mod complex;

use super::model::{CertificateError, CertificateResult};
pub(super) use columns::{Keep, reduce_columns};
pub(crate) use columns::{SparseColumn, reduce_with_basis};
pub(super) use complex::{BoundaryMatrix, FilteredComplex};

pub(crate) fn add_matrix_terms(
    total: &mut usize,
    count: usize,
    maximum: usize,
    label: &str,
) -> CertificateResult<()> {
    *total = total
        .checked_add(count)
        .ok_or_else(|| CertificateError::new("certificate term count overflows usize"))?;
    if *total > maximum {
        return Err(CertificateError::new(format!(
            "{total} {label} terms exceed the limit {maximum}"
        )));
    }
    Ok(())
}
