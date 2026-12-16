use std::collections::BTreeMap;

use crate::ProofError;
use crate::linear::Vector;

use super::claims::Term;

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct LinearMap {
    pub(crate) source_rank: usize,
    pub(crate) target_rank: usize,
    pub(crate) columns: Vec<Vector>,
}

impl LinearMap {
    pub(crate) fn identity(rank: usize) -> Self {
        Self {
            source_rank: rank,
            target_rank: rank,
            columns: (0..rank)
                .map(|position| Vector(BTreeMap::from([(position, 1)])))
                .collect(),
        }
    }

    pub(crate) fn compose(after: &Self, before: &Self, modulus: u32) -> Result<Self, ProofError> {
        if before.target_rank != after.source_rank {
            return Err(ProofError::new(
                "bipersistence map composition has incompatible ranks",
            ));
        }
        let columns = before
            .columns
            .iter()
            .map(|column| column.linear_combination(&after.columns, modulus))
            .collect();
        Ok(Self {
            source_rank: before.source_rank,
            target_rank: after.target_rank,
            columns,
        })
    }
}

pub(crate) fn coordinate_vector(
    terms: &[Term],
    dimension: usize,
    modulus: u32,
    message: &str,
) -> Result<Vector, ProofError> {
    if terms.windows(2).any(|pair| pair[0].basis >= pair[1].basis)
        || terms.iter().any(|term| {
            term.basis >= dimension || term.coefficient == 0 || term.coefficient >= modulus
        })
    {
        return Err(ProofError::new(message));
    }
    Ok(Vector(
        terms
            .iter()
            .map(|term| (term.basis, term.coefficient))
            .collect(),
    ))
}

pub(crate) fn public_terms(vector: &Vector) -> Vec<Term> {
    vector
        .0
        .iter()
        .map(|(&basis, &coefficient)| Term { basis, coefficient })
        .collect()
}
