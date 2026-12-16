use std::collections::BTreeMap;

use crate::{ProofBar, ProofError};

use super::model::{ChangeColumn, DecodedExplicit, Simplex, SparseColumn, compare_bars};
use super::{VerifiedExplicitPersistence, VerifiedExplicitSimplices, proof_error};

pub(crate) fn verify_decoded(
    mut decoded: DecodedExplicit,
) -> Result<(VerifiedExplicitPersistence, VerifiedExplicitSimplices), ProofError> {
    for simplices in &mut decoded.complex {
        simplices.sort_unstable_by(|left, right| {
            left.grade
                .total_cmp(&right.grade)
                .then_with(|| right.vertices.iter().rev().cmp(left.vertices.iter().rev()))
        });
    }
    let bars = verify_reductions(&decoded.complex, &decoded.columns, decoded.modulus)?;
    if !same_bars(&bars, &decoded.bars) {
        return Err(proof_error(
            "explicit diagram differs from the checked reductions",
        ));
    }
    let simplex_counts = decoded.complex.iter().map(Vec::len).collect();
    let change_columns = decoded.columns.iter().map(Vec::len).sum();
    let summary = VerifiedExplicitPersistence {
        max_homology_dimension: decoded.max_homology_dimension,
        modulus: decoded.modulus,
        vertices: decoded.labels.len(),
        simplex_counts,
        change_columns,
        change_terms: decoded.change_terms,
        bars,
    };
    Ok((summary, VerifiedExplicitSimplices(decoded.complex)))
}

fn build_boundaries(
    faces: &[Simplex],
    simplices: &[Simplex],
    modulus: u32,
) -> Result<Vec<SparseColumn>, ProofError> {
    if simplices.is_empty() {
        return Ok(Vec::new());
    }
    let rows = faces
        .iter()
        .enumerate()
        .map(|(position, simplex)| (simplex.vertices.as_slice(), position))
        .collect();
    let mut scratch = Vec::new();
    simplices
        .iter()
        .map(|simplex| simplex_boundary(simplex, &rows, modulus, &mut scratch))
        .collect()
}

fn simplex_boundary(
    simplex: &Simplex,
    rows: &BTreeMap<&[usize], usize>,
    modulus: u32,
    scratch: &mut Vec<usize>,
) -> Result<SparseColumn, ProofError> {
    let mut column = SparseColumn::default();
    simplex.try_for_each_face(scratch, |removed, face| {
        let row = rows
            .get(face)
            .copied()
            .ok_or_else(|| proof_error("explicit simplex boundary omits a face"))?;
        let coefficient = if removed % 2 == 0 {
            1
        } else {
            u64::from(modulus - 1)
        };
        column.insert(row, coefficient);
        Ok(())
    })?;
    Ok(column)
}

fn verify_reductions(
    complex: &[Vec<Simplex>],
    dimensions: &[Vec<ChangeColumn>],
    modulus: u32,
) -> Result<Vec<ProofBar>, ProofError> {
    if complex.len().saturating_sub(1) != dimensions.len() {
        return Err(proof_error(
            "explicit reduction count differs from the complex",
        ));
    }
    let mut bars = Vec::new();
    let mut births = vec![true; complex[0].len()];
    for (dimension, (simplices, columns)) in complex.windows(2).zip(dimensions).enumerate() {
        let faces = &simplices[0];
        let cofaces = &simplices[1];
        let boundaries = build_boundaries(faces, cofaces, modulus)?;
        let Pivots {
            births: next_births,
            deaths,
        } = verify_matrix(dimension + 1, &boundaries, columns, modulus)?;
        append_bars(dimension, &births, &deaths, faces, cofaces, &mut bars);
        births = next_births;
    }
    bars.sort_unstable_by(compare_bars);
    Ok(bars)
}

struct Pivots {
    births: Vec<bool>,
    deaths: BTreeMap<usize, usize>,
}

fn verify_matrix(
    dimension: usize,
    boundaries: &[SparseColumn],
    columns: &[ChangeColumn],
    modulus: u32,
) -> Result<Pivots, ProofError> {
    if boundaries.len() != columns.len() {
        return Err(proof_error(format!(
            "explicit dimension {dimension} has the wrong change column count"
        )));
    }
    let mut pivots = Pivots {
        births: Vec::with_capacity(columns.len()),
        deaths: BTreeMap::new(),
    };
    for (target, transform) in columns.iter().enumerate() {
        validate_change_column(dimension, target, transform, modulus)?;
        let pivot = apply_change_column(transform, boundaries, modulus).pivot();
        if pivot.is_some_and(|row| pivots.deaths.insert(row, target).is_some()) {
            return Err(proof_error(format!(
                "explicit dimension {dimension} repeats a reduced pivot"
            )));
        }
        pivots.births.push(pivot.is_none());
    }
    Ok(pivots)
}

fn validate_change_column(
    dimension: usize,
    target: usize,
    column: &ChangeColumn,
    modulus: u32,
) -> Result<(), ProofError> {
    let unit = column
        .terms
        .last()
        .is_some_and(|term| term.index == target && term.coefficient == 1);
    if !unit {
        return Err(proof_error(format!(
            "explicit dimension {dimension} change column {target} is not unit triangular"
        )));
    }
    let canonical = column
        .terms
        .iter()
        .all(|term| term.index <= target && term.coefficient > 0 && term.coefficient < modulus)
        && column
            .terms
            .windows(2)
            .all(|pair| pair[0].index < pair[1].index);
    if !canonical {
        return Err(proof_error(format!(
            "explicit dimension {dimension} change column {target} is not canonical"
        )));
    }
    Ok(())
}

fn apply_change_column(
    transform: &ChangeColumn,
    boundaries: &[SparseColumn],
    modulus: u32,
) -> SparseColumn {
    let mut column = SparseColumn::default();
    for term in &transform.terms {
        column.add_scaled(
            &boundaries[term.index],
            u64::from(term.coefficient),
            u64::from(modulus),
        );
    }
    column
}

fn append_bars(
    dimension: usize,
    births: &[bool],
    deaths: &BTreeMap<usize, usize>,
    faces: &[Simplex],
    cofaces: &[Simplex],
    output: &mut Vec<ProofBar>,
) {
    for (position, &is_birth) in births.iter().enumerate() {
        if !is_birth {
            continue;
        }
        let birth = faces[position].grade;
        let death = deaths
            .get(&position)
            .map_or(f64::INFINITY, |&column| cofaces[column].grade);
        if death > birth {
            output.push(ProofBar {
                dimension,
                birth,
                death,
            });
        }
    }
}

fn same_bars(left: &[ProofBar], right: &[ProofBar]) -> bool {
    left.len() == right.len()
        && left.iter().zip(right).all(|(left, right)| {
            left.dimension == right.dimension
                && left.birth.to_bits() == right.birth.to_bits()
                && left.death.to_bits() == right.death.to_bits()
        })
}
