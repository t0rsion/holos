use std::collections::BTreeMap;

use crate::linear::{SparseVector, reduce_by_basis};
use crate::{Error, Result};

use super::model::*;

pub(crate) fn restricted_rows(
    source: &CohomologySpace,
    target_simplices: &[Vec<usize>],
    target_coboundaries: &[SparseVector],
) -> Vec<SparseVector> {
    source
        .basis_vectors
        .iter()
        .map(|vector| {
            let mut restricted = SparseVector::default();
            for (&position, &coefficient) in &vector.0 {
                if let Ok(target_position) =
                    target_simplices.binary_search(&source.simplices[position])
                {
                    restricted.insert(target_position, coefficient);
                }
            }
            reduce_by_basis(&mut restricted, target_coboundaries, source.modulus as u64);
            restricted
        })
        .collect()
}

pub(crate) fn checked_coordinate_vector(
    coordinates: &[(usize, u32)],
    rank: usize,
    modulus: u32,
    message: &str,
) -> Result<SparseVector> {
    if coordinates.windows(2).any(|pair| pair[0].0 >= pair[1].0)
        || coordinates.iter().any(|&(position, coefficient)| {
            position >= rank || coefficient == 0 || coefficient >= modulus
        })
    {
        return Err(Error::InvalidInput(message.into()));
    }
    let mut vector = SparseVector::default();
    for &(position, coefficient) in coordinates {
        vector.insert(position, coefficient);
    }
    Ok(vector)
}

pub(crate) fn basis_positions(space: &CohomologySpace) -> BTreeMap<CohomologyClassId, usize> {
    space
        .basis
        .iter()
        .enumerate()
        .map(|(position, class)| (class.id, position))
        .collect()
}

pub(crate) fn combine_relation_new(
    coefficients: &SparseVector,
    relation_rows: &[SparseVector],
    old_rank: usize,
    modulus: u64,
) -> SparseVector {
    let mut target = SparseVector::default();
    for (&relation_position, &coefficient) in &coefficients.0 {
        for (&position, &value) in relation_rows[relation_position].0.range(old_rank..) {
            target.add_term(
                position - old_rank,
                u64::from(coefficient) * u64::from(value),
                modulus,
            );
        }
    }
    target
}

pub(crate) fn continuation_result(
    old: &CohomologySpace,
    new: &CohomologySpace,
    selected: SparseVector,
    kind: CohomologyContinuationKind,
    target: SparseVector,
    ambiguity: Vec<SparseVector>,
) -> CohomologyContinuation {
    CohomologyContinuation {
        old_space: old.id,
        new_space: new.id,
        kind,
        old: relation_terms(&old.basis, &selected),
        new: relation_terms(&new.basis, &target),
        ambiguity: ambiguity
            .iter()
            .map(|vector| relation_terms(&new.basis, vector))
            .collect(),
    }
}

pub(crate) fn coordinates_in_basis(
    vector: &SparseVector,
    basis: &[SparseVector],
    modulus: u64,
) -> Result<SparseVector> {
    let mut residual = vector.clone();
    let mut coordinates = SparseVector::default();
    for (position, basis_vector) in basis.iter().enumerate() {
        let pivot = basis_vector
            .leading()
            .expect("a reduced basis does not contain zero")
            .0;
        if let Some(&coefficient) = residual.0.get(&pivot) {
            coordinates.insert(position, coefficient);
            residual.add_scaled(basis_vector, modulus - u64::from(coefficient), modulus);
        }
    }
    if !residual.is_zero() {
        return Err(Error::InvalidInput(
            "restricted cocycle is outside the target cohomology basis".into(),
        ));
    }
    Ok(coordinates)
}

pub(crate) fn relation_terms(
    basis: &[CohomologyClass],
    coefficients: &SparseVector,
) -> Vec<CohomologyRelationTerm> {
    coefficients
        .0
        .iter()
        .map(|(&position, &coefficient)| CohomologyRelationTerm {
            class: basis[position].id,
            coefficient,
        })
        .collect()
}
