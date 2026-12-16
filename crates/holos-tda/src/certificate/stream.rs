//! Retain the checked columns needed by one H1 class space.

use rustc_hash::{FxHashMap, FxHashSet};

use crate::{CriticalPair, Diagram};

use super::model::{CertificateError, CertificateLimits, CertificateResult, ChangeColumn};
use super::reduction::{BoundaryMatrix, FilteredComplex, Keep, SparseColumn, reduce_columns};
use super::verify::{BoundaryProduct, Pivots, ProductScratch, birth_edges, checked_diagram};

pub(super) struct WitnessColumns {
    births: Vec<bool>,
    pub(super) edges: FxHashMap<usize, ChangeColumn>,
    pub(super) triangles: FxHashMap<usize, (BoundaryProduct, ChangeColumn)>,
}

impl WitnessColumns {
    pub(super) fn is_birth(&self, index: usize) -> CertificateResult<bool> {
        self.births
            .get(index)
            .copied()
            .ok_or_else(|| CertificateError::new("birth edge is outside the reduction"))
    }
}

pub(super) fn witness_columns(
    complex: &FilteredComplex,
    modulus: u32,
    pairs: &[CriticalPair],
    limits: CertificateLimits,
) -> CertificateResult<(WitnessColumns, Diagram)> {
    // Birth keys only guide retention. The ordered search validates each pair it visits.
    let pairs = if pairs.len() > limits.max_bars {
        &[]
    } else {
        pairs
    };
    let (essential, finite) = requested_births(complex, pairs);
    let mut terms = 0;
    let mut edges = FxHashMap::default();
    let pivots = complex.edge_boundaries(modulus).reduce_checked(
        limits,
        &mut terms,
        |index, column, transform| {
            if column.pivot().is_none() && essential.contains(&index) {
                edges.insert(index, transform.change_column());
            }
        },
    )?;
    let births = birth_edges(complex, pivots);
    let mut triangles = FxHashMap::default();
    let deaths = complex.triangle_boundaries(modulus).reduce_checked(
        limits,
        &mut terms,
        |index, column, transform| {
            if column.pivot().is_some_and(|(row, _)| finite.contains(&row)) {
                triangles.insert(index, (column.iter().collect(), transform.change_column()));
            }
        },
    )?;
    let diagram = checked_diagram(complex, &births, &deaths, limits)?;
    // A zero edge column can still be the pivot of a reduced triangle.
    edges.retain(|row, _| !deaths.contains_key(row));
    let columns = WitnessColumns {
        births,
        edges,
        triangles,
    };
    Ok((columns, diagram))
}

fn requested_births(
    complex: &FilteredComplex,
    pairs: &[CriticalPair],
) -> (FxHashSet<usize>, FxHashSet<usize>) {
    let mut essential = FxHashSet::default();
    let mut finite = FxHashSet::default();
    for pair in pairs {
        let &[u, v] = pair.birth.vertices.as_slice() else {
            continue;
        };
        if let Some(&index) = complex.edge_rows.get(&(u, v)) {
            if pair.death.is_some() {
                finite.insert(index);
            } else {
                essential.insert(index);
            }
        }
    }
    (essential, finite)
}

impl<const N: usize> BoundaryMatrix<'_, N> {
    fn reduce_checked(
        &self,
        limits: CertificateLimits,
        total_terms: &mut usize,
        mut visit: impl FnMut(usize, &SparseColumn, &SparseColumn),
    ) -> CertificateResult<Pivots> {
        let mut pivots = Pivots::default();
        let mut product = ProductScratch::new(self.row_count);
        reduce_columns(
            self.columns(),
            self.modulus,
            limits.max_terms,
            "change-of-basis",
            total_terms,
            Keep::Pivots,
            |index, reduced, transform| {
                self.checked_column(index, transform.iter(), &mut pivots, &mut product)?;
                check_product(reduced, &mut product)?;
                visit(index, reduced, transform);
                Ok(())
            },
        )?;
        Ok(pivots)
    }
}

fn check_product(reduced: &SparseColumn, product: &mut ProductScratch) -> CertificateResult<()> {
    if !reduced.iter().eq(product.terms()) {
        return Err(CertificateError::new(
            "change column has the wrong boundary",
        ));
    }
    Ok(())
}

#[cfg(test)]
impl WitnessColumns {
    pub(super) fn from_certificate(
        complex: &FilteredComplex,
        certificate: &super::ReductionCertificate,
    ) -> CertificateResult<Self> {
        let edge_matrix = complex.edge_boundaries(certificate.modulus());
        let mut pivots = Pivots::default();
        let mut product = ProductScratch::new(edge_matrix.row_count);
        let mut edges = FxHashMap::default();
        for (index, change) in certificate.edge_columns().iter().enumerate() {
            edge_matrix.checked_column(index, change.iter(), &mut pivots, &mut product)?;
            edges.insert(index, change.clone());
        }
        let births = birth_edges(complex, pivots);
        let triangle_matrix = complex.triangle_boundaries(certificate.modulus());
        let mut pivots = Pivots::default();
        let mut product = ProductScratch::new(triangle_matrix.row_count);
        let mut triangles = FxHashMap::default();
        for (index, change) in certificate.triangle_columns().iter().enumerate() {
            triangle_matrix.checked_column(index, change.iter(), &mut pivots, &mut product)?;
            triangles.insert(index, (product.terms().collect(), change.clone()));
        }
        edges.retain(|row, _| !pivots.contains_key(row));
        Ok(Self {
            births,
            edges,
            triangles,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{CertificateTerm, SparseDistanceMatrix};

    fn transform(terms: &[(usize, u32)]) -> ChangeColumn {
        ChangeColumn {
            terms: terms
                .iter()
                .map(|&(index, coefficient)| CertificateTerm { index, coefficient })
                .collect(),
        }
    }

    #[test]
    fn independent_product_rejects_a_false_zero_and_a_repeated_pivot() {
        let input =
            SparseDistanceMatrix::from_triplets(3, &[(0, 1, 1.0), (1, 2, 2.0), (0, 2, 3.0)])
                .unwrap();
        let complex = FilteredComplex::build(&input, 3.0, CertificateLimits::default()).unwrap();
        let matrix = complex.edge_boundaries(5);
        let mut pivots = Pivots::default();
        let mut product = ProductScratch::new(matrix.row_count);
        let zero = SparseColumn::default();
        let cycle = transform(&[(0, 4), (1, 4), (2, 1)]);
        matrix
            .checked_column(2, cycle.iter(), &mut pivots, &mut product)
            .unwrap();
        check_product(&zero, &mut product).unwrap();
        assert!(pivots.is_empty());
        let open = transform(&[(0, 4), (2, 1)]);
        matrix
            .checked_column(2, open.iter(), &mut pivots, &mut product)
            .unwrap();
        assert!(check_product(&zero, &mut product).is_err());
        let mut pivots = Pivots::default();
        matrix
            .checked_column(1, transform(&[(1, 1)]).iter(), &mut pivots, &mut product)
            .unwrap();
        assert_eq!(
            matrix
                .checked_column(2, open.iter(), &mut pivots, &mut product)
                .unwrap_err()
                .message(),
            "edge reduced columns 1 and 2 share pivot 2"
        );
        for bad in [
            transform(&[(0, 1), (0, 1), (2, 1)]),
            transform(&[(2, 2)]),
            transform(&[(1, 5), (2, 1)]),
            transform(&[(3, 1)]),
        ] {
            assert!(
                matrix
                    .checked_column(2, bad.iter(), &mut Pivots::default(), &mut product)
                    .is_err()
            );
        }
    }
}
