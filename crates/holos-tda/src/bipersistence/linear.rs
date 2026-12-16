//! Sparse finite-field linear algebra for bipersistence maps and queries.

use std::collections::BTreeMap;

use crate::linear::SparseVector;
use crate::{Error, Result};

use super::{BipersistenceMap, BipersistenceTerm};

#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct LinearMap {
    pub(super) target_rank: usize,
    pub(super) columns: Vec<SparseVector>,
}

impl LinearMap {
    pub(super) fn identity(rank: usize) -> Self {
        Self {
            target_rank: rank,
            columns: (0..rank)
                .map(|position| SparseVector(BTreeMap::from([(position, 1)])))
                .collect(),
        }
    }

    pub(super) fn apply_cover(
        &mut self,
        cover: &BipersistenceMap,
        target_rank: usize,
        modulus: u32,
    ) -> Result<()> {
        if self.target_rank != cover.columns.len() {
            return Err(Error::InvalidInput(
                "bipersistence map composition has incompatible ranks".into(),
            ));
        }
        for column in &mut self.columns {
            let mut image = SparseVector::default();
            for (&middle, &factor) in &column.0 {
                for term in &cover.columns[middle].image {
                    image.add_term(
                        term.basis_index,
                        u64::from(factor) * u64::from(term.coefficient),
                        u64::from(modulus),
                    );
                }
            }
            *column = image;
        }
        self.target_rank = target_rank;
        Ok(())
    }
}

pub(super) fn coordinate_vector(
    terms: &[BipersistenceTerm],
    rank: usize,
    modulus: u32,
    message: &str,
) -> Result<SparseVector> {
    validate_terms(terms, rank, modulus, message)?;
    Ok(SparseVector(
        terms
            .iter()
            .map(|term| (term.basis_index, term.coefficient))
            .collect(),
    ))
}

pub(super) fn validate_terms(
    terms: &[BipersistenceTerm],
    rank: usize,
    modulus: u32,
    message: &str,
) -> Result<()> {
    if terms
        .windows(2)
        .any(|pair| pair[0].basis_index >= pair[1].basis_index)
        || terms.iter().any(|term| {
            term.basis_index >= rank || term.coefficient == 0 || term.coefficient >= modulus
        })
    {
        return Err(Error::InvalidInput(message.into()));
    }
    Ok(())
}

pub(super) fn public_terms(vector: &SparseVector) -> Vec<BipersistenceTerm> {
    vector
        .0
        .iter()
        .map(|(&basis_index, &coefficient)| BipersistenceTerm {
            basis_index,
            coefficient,
        })
        .collect()
}

pub(super) fn negate(value: u32, modulus: u32) -> u32 {
    if value == 0 { 0 } else { modulus - value }
}

pub(super) fn checked_term_sum(
    total: usize,
    count: usize,
    limits: super::BipersistenceLimits,
) -> Result<usize> {
    let next = total
        .checked_add(count)
        .ok_or_else(|| Error::InvalidInput("rectangle coefficient count overflows".into()))?;
    if next > limits.max_linear_terms {
        return Err(Error::InvalidInput(format!(
            "rectangle coefficient count exceeds the limit {}",
            limits.max_linear_terms
        )));
    }
    Ok(next)
}
