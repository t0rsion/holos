use rustc_hash::FxHashMap;

use super::GradedComplex;
use crate::certificate::reduction::{SparseColumn, add_matrix_terms, reduce_with_basis};
use crate::certificate::{
    CertificateError, CertificateLimits, CertificateTerm, ChangeColumn, ProductScratch,
};
use crate::{Bar, Diagram};

pub(crate) fn reduce_all_dimensions(
    complex: &GradedComplex<'_>,
    modulus: u32,
    limits: CertificateLimits,
) -> Result<Vec<Vec<ChangeColumn>>, CertificateError> {
    let mut columns = Vec::with_capacity(complex.simplices.len() - 1);
    let mut total_terms = 0;
    for dimension in 1..complex.simplices.len() {
        let boundaries = (0..complex.simplices[dimension].len()).map(|index| {
            let mut column = SparseColumn::with_capacity(dimension + 1);
            for (row, sign) in complex.boundary(dimension, index, modulus) {
                column.insert(row, sign);
            }
            column
        });
        columns.push(reduce_with_basis(
            boundaries,
            modulus,
            limits.max_terms,
            "graded change",
            &mut total_terms,
        )?);
    }
    Ok(columns)
}

pub(crate) fn check_all(
    complex: GradedComplex<'_>,
    modulus: u32,
    columns: &[Vec<ChangeColumn>],
    limits: CertificateLimits,
) -> Result<Diagram, CertificateError> {
    if columns.len() + 1 != complex.simplices.len() {
        return Err(CertificateError::new(
            "graded reduction count differs from the filtered complex",
        ));
    }
    let mut diagram = Diagram::default();
    let mut total_terms = 0usize;
    let mut previous_zero_columns = Vec::<bool>::new();
    for (dim, changes) in columns.iter().enumerate() {
        let checked = check_matrix(
            &complex,
            dim + 1,
            changes,
            modulus,
            limits,
            &mut total_terms,
        )?;
        for (position, simplex) in complex.simplices[dim].iter().enumerate() {
            if dim > 0 && !previous_zero_columns[position] {
                continue;
            }
            let birth = simplex.grade().value();
            let death = checked
                .death_columns
                .get(&position)
                .map_or(f64::INFINITY, |&column| {
                    complex.simplices[dim + 1][column].grade().value()
                });
            if death > birth {
                limits.push_bar(&mut diagram, Bar { dim, birth, death })?;
            }
        }
        previous_zero_columns = checked.zero_columns;
    }
    diagram.canonicalize();
    Ok(diagram)
}

fn check_matrix(
    complex: &GradedComplex<'_>,
    dimension: usize,
    columns: &[ChangeColumn],
    modulus: u32,
    limits: CertificateLimits,
    total_terms: &mut usize,
) -> Result<CheckedMatrix, CertificateError> {
    let count = complex.simplices[dimension].len();
    if count != columns.len() {
        return Err(CertificateError::new(format!(
            "dimension {dimension} has {count} boundary columns but the certificate records {}",
            columns.len()
        )));
    }
    let mut zero_columns = Vec::with_capacity(columns.len());
    let mut death_columns = FxHashMap::default();
    let mut product = ProductScratch::new(complex.simplices[dimension - 1].len());
    for (target, transform) in columns.iter().enumerate() {
        add_matrix_terms(
            total_terms,
            transform.terms.len(),
            limits.max_terms,
            "graded certificate",
        )?;
        validate_change_column(dimension, target, transform, modulus)?;
        let pivot = product.multiply(transform.iter(), modulus, |i| {
            complex.boundary(dimension, i, modulus)
        });
        if let Some(pivot) = pivot {
            if death_columns.insert(pivot, target).is_some() {
                return Err(CertificateError::new(format!(
                    "dimension {dimension} reduction repeats pivot {pivot}"
                )));
            }
            zero_columns.push(false);
        } else {
            zero_columns.push(true);
        }
    }
    Ok(CheckedMatrix {
        zero_columns,
        death_columns,
    })
}

struct CheckedMatrix {
    zero_columns: Vec<bool>,
    death_columns: FxHashMap<usize, usize>,
}

fn validate_change_column(
    dimension: usize,
    target: usize,
    column: &ChangeColumn,
    modulus: u32,
) -> Result<(), CertificateError> {
    if column.terms.is_empty()
        || column.terms.last()
            != Some(&CertificateTerm {
                index: target,
                coefficient: 1,
            })
    {
        return Err(CertificateError::new(format!(
            "dimension {dimension} change column {target} is not unit triangular"
        )));
    }
    let mut previous = None;
    for term in &column.terms {
        if term.index > target
            || previous.is_some_and(|value| value >= term.index)
            || term.coefficient == 0
            || term.coefficient >= modulus
        {
            return Err(CertificateError::new(format!(
                "dimension {dimension} change column {target} is not canonical"
            )));
        }
        previous = Some(term.index);
    }
    Ok(())
}
