//! Persistence proof and certificate bindings.

use pyo3::prelude::*;

use super::common::*;

#[pyfunction]
#[pyo3(signature = (simplices, max_dim=1, modulus=2))]
pub(crate) fn compile_explicit_persistence(
    py: Python<'_>,
    simplices: Vec<(Vec<usize>, f64)>,
    max_dim: usize,
    modulus: u32,
) -> PyResult<ExplicitRecord> {
    py.detach(|| {
        let limits = CertificateLimits::default();
        let certificate =
            ExplicitReductionCertificate::from_simplices(simplices, max_dim, modulus, limits)
                .map_err(display_err)?;
        let bytes = certificate.encode(limits).map_err(display_err)?;
        let simplex_counts = certificate
            .complex()
            .simplices()
            .iter()
            .map(Vec::len)
            .collect();
        let column_counts = certificate.columns().iter().map(Vec::len).collect();
        Ok((
            bytes,
            to_bars(certificate.diagram().clone()),
            simplex_counts,
            column_counts,
        ))
    })
}
