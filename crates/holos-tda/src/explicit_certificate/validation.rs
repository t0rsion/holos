use crate::certificate::{CertificateError, CertificateLimits};
use crate::filtration::{FilteredSimplicialComplex, ScalarGrade};
use crate::{Diagram, FilteredSimplex};

pub(super) fn group_simplices(
    simplices: impl Iterator<Item = Result<(Vec<usize>, f64), CertificateError>>,
    max_dimension: usize,
    limits: CertificateLimits,
) -> Result<FilteredSimplicialComplex<ScalarGrade>, CertificateError> {
    if max_dimension > limits.max_dimension {
        return Err(certificate_error(format!(
            "max_dim exceeds the certificate limit of {}",
            limits.max_dimension
        )));
    }
    let count = max_dimension
        .checked_add(2)
        .ok_or_else(|| certificate_error("simplex dimension count overflows"))?;
    let mut groups = Vec::new();
    groups
        .try_reserve_exact(count)
        .map_err(|_| certificate_error("too many simplex dimensions"))?;
    groups.resize_with(count, Vec::new);
    for row in simplices {
        let (vertices, value) = row?;
        insert_simplex(&mut groups, vertices, value, limits)?;
    }
    let mut labels: Vec<_> = groups[0].iter().map(|s| s.vertices()[0]).collect();
    labels.sort_unstable();
    labels.dedup();
    FilteredSimplicialComplex::new(labels, groups).map_err(|e| certificate_error(e.to_string()))
}

fn insert_simplex(
    groups: &mut Vec<Vec<FilteredSimplex<ScalarGrade>>>,
    vertices: Vec<usize>,
    value: f64,
    limits: CertificateLimits,
) -> Result<(), CertificateError> {
    // All 2^n - 1 nonempty faces must fit in the complex.
    if vertices.len() > usize::BITS as usize {
        return Err(certificate_error("the simplex has too many faces to store"));
    }
    let dimension = vertices
        .len()
        .checked_sub(1)
        .ok_or_else(|| certificate_error("an explicit simplex cannot be empty"))?;
    if dimension >= groups.len() {
        groups.resize_with(dimension + 1, Vec::new);
    }
    if groups[dimension].len() >= limits.simplex_limit(dimension) {
        return Err(count_error(dimension));
    }
    let grade = ScalarGrade::new(value).map_err(|e| certificate_error(e.to_string()))?;
    groups[dimension].push(FilteredSimplex::new(vertices, grade));
    Ok(())
}

pub(super) fn validate_parameters(
    complex: &FilteredSimplicialComplex<ScalarGrade>,
    max_homology_dimension: usize,
    modulus: u32,
    limits: CertificateLimits,
) -> Result<(), CertificateError> {
    if max_homology_dimension > limits.max_dimension
        || max_homology_dimension >= complex.max_dimension()
    {
        return Err(certificate_error(
            "explicit complex does not cover the requested homology dimensions",
        ));
    }
    if crate::solver::validate_modulus(modulus).is_err() {
        return Err(certificate_error(
            "explicit certificate modulus must be a prime below 32768",
        ));
    }
    validate_complex_counts(complex, max_homology_dimension, limits)
}

fn validate_complex_counts(
    complex: &FilteredSimplicialComplex<ScalarGrade>,
    max_homology_dimension: usize,
    limits: CertificateLimits,
) -> Result<(), CertificateError> {
    for dimension in 0..=max_homology_dimension + 1 {
        let count = complex.simplices()[dimension].len();
        if count > limits.simplex_limit(dimension) {
            return Err(count_error(dimension));
        }
    }
    Ok(())
}

fn count_error(dimension: usize) -> CertificateError {
    certificate_error(format!(
        "explicit simplex count in dimension {dimension} exceeds its limit"
    ))
}

pub(super) fn diagrams_equal(left: &Diagram, right: &Diagram) -> bool {
    left.bars.len() == right.bars.len()
        && left.bars.iter().zip(&right.bars).all(|(left, right)| {
            left.dim == right.dim
                && left.birth.to_bits() == right.birth.to_bits()
                && left.death.to_bits() == right.death.to_bits()
        })
}

pub(super) fn certificate_error(message: impl Into<String>) -> CertificateError {
    CertificateError::new(message)
}
