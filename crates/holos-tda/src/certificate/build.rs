//! Certificate construction.

use crate::{Diagram, RipsParams, SparseDistanceMatrix, rips_persistence_sparse};

use super::model::{
    CertificateError, CertificateLimits, CertificateResult, ChangeColumn, ReductionCertificate,
};
use super::reduction::{BoundaryMatrix, FilteredComplex, reduce_with_basis};
use super::verify::{
    check_reductions, checked_threshold, diagram_bits_equal, graph_digest, validate_header,
};

pub(super) fn check_compute_diagram(
    computed: &Diagram,
    checked: &Diagram,
) -> CertificateResult<()> {
    if !diagram_bits_equal(computed, checked) {
        return Err(CertificateError::new(format!(
            "reference certificate diagram differs from the compute engine: expected {:?}, got {:?}",
            computed.bars, checked.bars
        )));
    }
    Ok(())
}

impl<const N: usize> BoundaryMatrix<'_, N> {
    fn reduce_full(
        &self,
        limits: CertificateLimits,
        terms: &mut usize,
    ) -> CertificateResult<Vec<ChangeColumn>> {
        reduce_with_basis(
            self.columns(),
            self.modulus,
            limits.max_terms,
            "change-of-basis",
            terms,
        )
    }
}

impl ReductionCertificate {
    /// Produce an exact H0 and H1 reduction certificate.
    ///
    /// The producer uses an explicit reference reduction. It is separate
    /// from the implicit compute engine and is limited by
    /// [`CertificateLimits`].
    pub fn build(
        input: &SparseDistanceMatrix,
        params: &RipsParams,
        limits: CertificateLimits,
    ) -> std::result::Result<Self, CertificateError> {
        let modulus = params.modulus;
        validate_header(input, params.max_dim, modulus, limits)?;
        let threshold = checked_threshold(params.threshold)?;
        let complex = FilteredComplex::build(input, threshold, limits)?;
        let mut terms = 0;
        let edge_columns = complex
            .edge_boundaries(modulus)
            .reduce_full(limits, &mut terms)?;
        let triangle_columns = complex
            .triangle_boundaries(modulus)
            .reduce_full(limits, &mut terms)?;
        let diagram =
            check_reductions(&complex, modulus, &edge_columns, &triangle_columns, limits)?;
        drop(complex);
        let computed = rips_persistence_sparse(input, params)
            .map_err(|error| CertificateError::new(error.to_string()))?;
        check_compute_diagram(&computed, &diagram)?;
        Ok(Self {
            vertex_count: input.len(),
            threshold: params.threshold,
            modulus,
            graph_digest: graph_digest(input, threshold),
            edge_columns,
            triangle_columns,
            diagram,
        })
    }

    /// Vertex count bound to this certificate.
    pub fn vertex_count(&self) -> usize {
        self.vertex_count
    }

    /// Filtration threshold bound to this certificate.
    pub fn threshold(&self) -> Option<f64> {
        self.threshold
    }

    /// Prime coefficient modulus.
    pub fn modulus(&self) -> u32 {
        self.modulus
    }

    /// Digest of the thresholded graph.
    pub fn graph_digest(&self) -> &[u8; 32] {
        &self.graph_digest
    }

    /// Edge-boundary change-of-basis columns.
    pub fn edge_columns(&self) -> &[ChangeColumn] {
        &self.edge_columns
    }

    /// Triangle-boundary change-of-basis columns.
    pub fn triangle_columns(&self) -> &[ChangeColumn] {
        &self.triangle_columns
    }

    /// Diagram derived from the checked reduction.
    pub fn diagram(&self) -> &Diagram {
        &self.diagram
    }
}
