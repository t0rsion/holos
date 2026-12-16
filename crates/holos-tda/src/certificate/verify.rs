//! Certificate validation and diagram reconstruction.

use rustc_hash::FxHashMap;
use sha2::{Digest, Sha256};

use crate::field::{MODULUS_LIMIT, is_prime};
use crate::{Bar, Diagram, SparseDistanceMatrix};

use super::model::{
    CertificateError, CertificateLimits, CertificateResult, ChangeColumn, ReductionCertificate,
};
use super::reduction::{BoundaryMatrix, FilteredComplex, add_matrix_terms};

impl ReductionCertificate {
    /// Verify the change of basis, distinct pivots, and derived diagram.
    pub fn verify(
        &self,
        input: &SparseDistanceMatrix,
        limits: CertificateLimits,
    ) -> std::result::Result<Diagram, CertificateError> {
        validate_header(input, 1, self.modulus, limits)?;
        if input.len() != self.vertex_count {
            return Err(CertificateError::new(format!(
                "input has {} vertices, certificate records {}",
                input.len(),
                self.vertex_count
            )));
        }
        let threshold = checked_threshold(self.threshold)?;
        if graph_digest(input, threshold) != self.graph_digest {
            return Err(CertificateError::new(
                "thresholded graph binding does not match",
            ));
        }
        let complex = FilteredComplex::build(input, threshold, limits)?;
        let checked = check_reductions(
            &complex,
            self.modulus,
            &self.edge_columns,
            &self.triangle_columns,
            limits,
        )?;
        if !diagram_bits_equal(&checked, &self.diagram) {
            return Err(CertificateError::new(
                "recorded diagram differs from the checked reduction",
            ));
        }
        Ok(checked)
    }
}

pub(super) type Pivots = FxHashMap<usize, usize>;
pub(super) type BoundaryProduct = Vec<(usize, u64)>;

pub(super) fn check_reductions(
    complex: &FilteredComplex,
    modulus: u32,
    edge_columns: &[ChangeColumn],
    triangle_columns: &[ChangeColumn],
    limits: CertificateLimits,
) -> CertificateResult<Diagram> {
    let mut terms = 0;
    let edges = complex
        .edge_boundaries(modulus)
        .check_matrix(edge_columns, limits, &mut terms)?;
    let births = birth_edges(complex, edges);
    let deaths =
        complex
            .triangle_boundaries(modulus)
            .check_matrix(triangle_columns, limits, &mut terms)?;
    checked_diagram(complex, &births, &deaths, limits)
}

pub(super) fn birth_edges(complex: &FilteredComplex, edges: Pivots) -> Vec<bool> {
    let mut births = vec![true; complex.edges.len()];
    for index in edges.into_values() {
        births[index] = false;
    }
    births
}

fn checked_h0_diagram(
    complex: &FilteredComplex,
    births: &[bool],
    limits: CertificateLimits,
) -> CertificateResult<Diagram> {
    let mut diagram = Diagram::default();
    let mut add_h0 = |death| {
        limits.push_bar(
            &mut diagram,
            Bar {
                dim: 0,
                birth: 0.0,
                death,
            },
        )
    };
    let mut components = complex.vertex_count;
    for (index, edge) in complex.edges.iter().enumerate() {
        if !births[index] {
            components -= 1;
            if edge.value > 0.0 {
                add_h0(edge.value)?;
            }
        }
    }
    for _ in 0..components {
        add_h0(f64::INFINITY)?;
    }
    Ok(diagram)
}

pub(super) fn checked_diagram(
    complex: &FilteredComplex,
    births: &[bool],
    deaths: &Pivots,
    limits: CertificateLimits,
) -> CertificateResult<Diagram> {
    let mut diagram = checked_h0_diagram(complex, births, limits)?;
    for (index, edge) in complex.edges.iter().enumerate() {
        if !births[index] {
            continue;
        }
        let birth = edge.value;
        let death = deaths
            .get(&index)
            .map_or(f64::INFINITY, |&i| complex.triangles[i].value);
        if death > birth {
            limits.push_bar(
                &mut diagram,
                Bar {
                    dim: 1,
                    birth,
                    death,
                },
            )?;
        }
    }
    diagram.canonicalize();
    Ok(diagram)
}

impl<const N: usize> BoundaryMatrix<'_, N> {
    fn check_matrix(
        &self,
        columns: &[ChangeColumn],
        limits: CertificateLimits,
        total_terms: &mut usize,
    ) -> CertificateResult<Pivots> {
        if columns.len() != self.count {
            return Err(CertificateError::new(format!(
                "{} matrix has {} columns, certificate records {}",
                self.label,
                self.count,
                columns.len()
            )));
        }
        let mut pivots = Pivots::default();
        let mut product = ProductScratch::new(self.row_count);
        for (index, transform) in columns.iter().enumerate() {
            add_matrix_terms(
                total_terms,
                transform.terms.len(),
                limits.max_terms,
                "change-of-basis",
            )?;
            self.checked_column(index, transform.iter(), &mut pivots, &mut product)?;
        }
        Ok(pivots)
    }

    pub(super) fn checked_column(
        &self,
        index: usize,
        transform: impl Iterator<Item = (usize, u64)> + Clone,
        pivots: &mut Pivots,
        product: &mut ProductScratch,
    ) -> CertificateResult<()> {
        let label = self.label;
        check_change_column(label, index, transform.clone(), self.modulus)?;
        if let Some(pivot) = product.multiply(transform, self.modulus, |i| self.boundary(i)) {
            if let Some(previous) = pivots.insert(pivot, index) {
                return Err(CertificateError::new(format!(
                    "{label} reduced columns {previous} and {index} share pivot {pivot}"
                )));
            }
        }
        Ok(())
    }
}

impl ChangeColumn {
    pub(crate) fn iter(&self) -> impl Iterator<Item = (usize, u64)> + Clone {
        self.terms
            .iter()
            .map(|term| (term.index, u64::from(term.coefficient)))
    }
}

// Row indices are positions in the checked matrix, including for sparse vertex labels.
pub(crate) struct ProductScratch {
    sums: Vec<u16>,
    rows: Vec<usize>,
}

impl ProductScratch {
    pub(crate) fn new(row_count: usize) -> Self {
        Self {
            sums: vec![0; row_count],
            rows: Vec::new(),
        }
    }

    // Each oriented face has coefficient 1 or -1. Return the pivot of D * V.
    pub(crate) fn multiply<I: IntoIterator<Item = (usize, u64)>>(
        &mut self,
        transform: impl Iterator<Item = (usize, u64)>,
        modulus: u32,
        boundary: impl Fn(usize) -> I,
    ) -> Option<usize> {
        const _: () = assert!(MODULUS_LIMIT <= 1 << 15);
        let p = modulus as u16;
        for row in self.rows.drain(..) {
            self.sums[row] = 0;
        }
        for (index, coefficient) in transform {
            let a = coefficient as u16;
            for (row, sign) in boundary(index) {
                debug_assert!(sign == 1 || sign == u64::from(p - 1));
                let slot = &mut self.sums[row];
                // Zero marks an untouched row. A cancellation leaves p until the last face.
                if *slot == 0 {
                    self.rows.push(row);
                }
                let sum = *slot + if sign == 1 { a } else { p - a };
                *slot = if sum > p { sum - p } else { sum };
            }
        }
        let mut pivot = None;
        self.rows.retain(|&row| {
            if self.sums[row] == p {
                self.sums[row] = 0;
                return false;
            }
            pivot = pivot.max(Some(row));
            true
        });
        pivot
    }

    pub(super) fn terms(&mut self) -> impl Iterator<Item = (usize, u64)> {
        self.rows.sort_unstable();
        let sums = &self.sums;
        self.rows
            .iter()
            .map(move |&row| (row, u64::from(sums[row])))
    }
}

fn check_change_column(
    label: &str,
    column_index: usize,
    column: impl Iterator<Item = (usize, u64)>,
    modulus: u32,
) -> CertificateResult<()> {
    let mut last = None;
    for (term_index, term) in column.enumerate() {
        check_change_term(label, column_index, term_index, term, last, modulus)?;
        last = Some(term);
    }
    if last.is_none() {
        return Err(CertificateError::new(format!(
            "{label} change column {column_index} is empty"
        )));
    }
    if last != Some((column_index, 1)) {
        return Err(CertificateError::new(format!(
            "{label} change column {column_index} is not unit triangular"
        )));
    }
    Ok(())
}

fn check_change_term(
    label: &str,
    column_index: usize,
    term_index: usize,
    (index, coefficient): (usize, u64),
    previous: Option<(usize, u64)>,
    modulus: u32,
) -> CertificateResult<()> {
    if index > column_index {
        return Err(CertificateError::new(format!(
            "{label} change column {column_index} term {term_index} points forward"
        )));
    }
    if previous.is_some_and(|(previous, _)| previous >= index) {
        return Err(CertificateError::new(format!(
            "{label} change column {column_index} terms are not strictly ordered"
        )));
    }
    if coefficient == 0 || coefficient >= u64::from(modulus) {
        return Err(CertificateError::new(format!(
            "{label} change column {column_index} has invalid coefficient {coefficient}"
        )));
    }
    Ok(())
}

pub(super) fn validate_header(
    input: &SparseDistanceMatrix,
    max_dim: usize,
    modulus: u32,
    limits: CertificateLimits,
) -> std::result::Result<(), CertificateError> {
    if max_dim != 1 {
        return Err(CertificateError::new(
            "an algebraic certificate requires max_dim equal to 1",
        ));
    }
    if input.len() > limits.max_vertices {
        return Err(CertificateError::new(format!(
            "{} vertices exceed the limit {}",
            input.len(),
            limits.max_vertices
        )));
    }
    if !is_prime(modulus as u64) || modulus as u64 >= MODULUS_LIMIT {
        return Err(CertificateError::new(format!(
            "modulus must be a prime below {MODULUS_LIMIT}, got {modulus}"
        )));
    }
    Ok(())
}

pub(super) fn checked_threshold(
    threshold: Option<f64>,
) -> std::result::Result<f64, CertificateError> {
    let threshold = threshold.unwrap_or(f64::INFINITY);
    if threshold.is_nan() || threshold < 0.0 {
        return Err(CertificateError::new(format!(
            "threshold must be non-negative, got {threshold}"
        )));
    }
    Ok(threshold)
}

pub(super) fn graph_digest(input: &SparseDistanceMatrix, threshold: f64) -> [u8; 32] {
    let edges: Vec<_> = input
        .edges()
        .filter(|&(_, _, value)| value <= threshold)
        .collect();
    let mut hash = Sha256::new();
    hash.update(b"holos-certified-graph-v1");
    hash.update((input.len() as u64).to_be_bytes());
    hash.update((edges.len() as u64).to_be_bytes());
    for (u, v, value) in edges {
        hash.update((u as u64).to_be_bytes());
        hash.update((v as u64).to_be_bytes());
        hash.update(value.to_bits().to_be_bytes());
    }
    hash.finalize().into()
}

pub(super) fn inverse_mod(value: u64, modulus: u64) -> u64 {
    let mut result = 1u64;
    let mut base = value;
    let mut exponent = modulus - 2;
    while exponent > 0 {
        if exponent & 1 == 1 {
            result = result * base % modulus;
        }
        base = base * base % modulus;
        exponent >>= 1;
    }
    result
}

pub(super) fn diagram_bits_equal(a: &Diagram, b: &Diagram) -> bool {
    a.bars.len() == b.bars.len()
        && a.bars.iter().zip(&b.bars).all(|(a, b)| {
            a.dim == b.dim
                && a.birth.to_bits() == b.birth.to_bits()
                && a.death.to_bits() == b.death.to_bits()
        })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn products_cancel_and_reuse_rows() {
        let rows = [0, 63, 64, 8191, 8192, 65536];
        let last = rows.len() - 1;
        let mut product = ProductScratch::new(rows[last] + 1);
        for p in [2u32, 47, 32749] {
            let minus_one = u64::from(p - 1);
            let edge = |i: usize| {
                if i == last {
                    [(0, minus_one), (rows[last], 1)]
                } else {
                    [(rows[i], minus_one), (rows[i + 1], 1)]
                }
            };
            let path = (0..last).map(|i| (i, 1));
            assert_eq!(product.multiply(path, p, edge), Some(rows[last]));
            assert!(product.terms().eq([(0, minus_one), (rows[last], 1)]));

            let cycle = (0..last).map(|i| (i, minus_one)).chain([(last, 1)]);
            assert_eq!(product.multiply(cycle, p, edge), None);
            assert!(product.terms().next().is_none());

            let fan = [(0, 1), (1, 1), (2, 1)].into_iter();
            let signs = [1, minus_one, minus_one];
            assert_eq!(product.multiply(fan, p, |i| [(64, signs[i])]), Some(64));
            assert!(product.terms().eq([(64, minus_one)]));
        }
    }
}
