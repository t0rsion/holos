//! Exact class-space correspondences across persistence updates.
//!
//! Two updated filtrations need not admit a map in either direction. At a
//! scale where an old and a new class space are both live, their active
//! graphs have a canonical common subgraph. Restricting cocycles to that
//! subgraph gives two linear images in its first cohomology. Their exact
//! intersection is the correspondence reported here.

use std::collections::BTreeMap;

use crate::classes::gauge_fixed_rows;
use crate::linear::{SparseVector, full_relation, inverse_mod};
use crate::{BasisClassId, IntervalGroupId, PersistentClassSpace, Result, SparseDistanceMatrix};

/// One nonzero coefficient on a declared canonical basis vector.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct CorrespondenceTerm {
    /// Basis vector named by the coefficient.
    pub basis: BasisClassId,
    /// Coefficient in the shared prime field.
    pub coefficient: u32,
}

/// One equality between old and new linear combinations after restriction.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CorrespondenceVector {
    /// Nonzero old-basis coefficients.
    pub old: Vec<CorrespondenceTerm>,
    /// Nonzero new-basis coefficients.
    pub new: Vec<CorrespondenceTerm>,
}

/// Exact relation between one old and one new persistent class space.
#[derive(Debug, Clone, PartialEq)]
pub struct ClassCorrespondence {
    /// Old class space.
    pub old_space: IntervalGroupId,
    /// New class space.
    pub new_space: IntervalGroupId,
    /// Scale at which both spaces are restricted.
    pub scale: f64,
    /// Dimension of the declared old space.
    pub old_rank: usize,
    /// Dimension of the declared new space.
    pub new_rank: usize,
    /// Rank of the old image on the common subgraph.
    pub old_image_rank: usize,
    /// Rank of the new image on the common subgraph.
    pub new_image_rank: usize,
    /// Dimension of the exact image intersection.
    pub relation_rank: usize,
    /// Canonical basis for the relation.
    pub basis: Vec<CorrespondenceVector>,
}

impl ClassCorrespondence {
    /// True when the relation proves an isomorphism of the two full spaces.
    pub fn is_isomorphism(&self) -> bool {
        self.relation_rank == self.old_rank
            && self.relation_rank == self.new_rank
            && self.old_image_rank == self.old_rank
            && self.new_image_rank == self.new_rank
    }
}

/// Compute exact pairwise class-space correspondences across one update.
///
/// Each class must be valid on its own graph at its representative scale.
/// For two essential intervals, use the later scale only if the earlier
/// graph gains no edges between the scales. Otherwise restrict both
/// representatives to the earlier scale.
///
/// A record is returned only when the restricted images have a nonzero
/// intersection. Missing records do not prove that either class died. The
/// common subgraph can forget a class that exists on both full graphs.
pub fn class_correspondences(
    old_graph: &SparseDistanceMatrix,
    old_spaces: &[PersistentClassSpace],
    new_graph: &SparseDistanceMatrix,
    new_spaces: &[PersistentClassSpace],
    modulus: u32,
) -> Result<Vec<ClassCorrespondence>> {
    let field = crate::solver::validate_modulus(modulus)?;
    if old_graph.len() != new_graph.len() {
        return Ok(Vec::new());
    }
    for space in old_spaces {
        space.validate_classes(old_graph, modulus)?;
    }
    for space in new_spaces {
        space.validate_classes(new_graph, modulus)?;
    }
    let mut output = Vec::new();
    for old in old_spaces {
        for new in new_spaces {
            let Some(scale) = comparison_scale(old_graph, old, new_graph, new) else {
                continue;
            };
            let edges = common_edges(old_graph, new_graph, scale);
            let cocycles = old
                .basis
                .iter()
                .chain(&new.basis)
                .map(|class| &class.cocycle);
            let mut rows = gauge_fixed_rows(old_graph.len(), &edges, cocycles, field);
            let new_rows = rows.split_off(old.basis.len());
            let (old_image, left) = independent_image(rows, field);
            let (new_image, right) = independent_image(new_rows, field);
            let relation = full_relation(&old_image, &new_image, field);
            if relation.is_empty() {
                continue;
            }
            let basis = relation
                .into_iter()
                .map(|(x, y)| CorrespondenceVector {
                    old: terms(old, &left, x, field),
                    new: terms(new, &right, y, field),
                })
                .collect::<Vec<_>>();
            output.push(ClassCorrespondence {
                old_space: old.id,
                new_space: new.id,
                scale,
                old_rank: old.basis.len(),
                new_rank: new.basis.len(),
                old_image_rank: old_image.len(),
                new_image_rank: new_image.len(),
                relation_rank: basis.len(),
                basis,
            });
        }
    }
    output.sort_by(|left, right| {
        left.old_space
            .cmp(&right.old_space)
            .then(left.new_space.cmp(&right.new_space))
            .then(left.scale.total_cmp(&right.scale))
    });
    Ok(output)
}

fn comparison_scale(
    old_graph: &SparseDistanceMatrix,
    old: &PersistentClassSpace,
    new_graph: &SparseDistanceMatrix,
    new: &PersistentClassSpace,
) -> Option<f64> {
    let old_scale = old.basis.first()?.cocycle.scale;
    let new_scale = new.basis.first()?.cocycle.scale;
    let birth = old.interval.birth.max(new.interval.birth);
    let death = old.interval.death.min(new.interval.death);
    let (graph, low, high) = if old_scale <= new_scale {
        (old_graph, old_scale, new_scale)
    } else {
        (new_graph, new_scale, old_scale)
    };
    let scale = if death.is_infinite()
        && low < high
        && !graph.edges().any(|(_, _, d)| low < d && d <= high)
    {
        high
    } else {
        low
    };
    (scale >= birth && scale < death).then_some(scale)
}

fn common_edges(
    old: &SparseDistanceMatrix,
    new: &SparseDistanceMatrix,
    scale: f64,
) -> Vec<(usize, usize)> {
    old.edges()
        .filter(|&(u, v, value)| value <= scale && new.get(u, v) <= scale)
        .map(|(u, v, _)| (u, v))
        .collect()
}

/// Keep one preimage per independent row. A kernel vector on just
/// one side restricts to zero and contributes no correspondence.
fn independent_image(
    rows: Vec<SparseVector>,
    modulus: u64,
) -> (Vec<SparseVector>, Vec<SparseVector>) {
    let mut image = BTreeMap::<usize, (SparseVector, SparseVector)>::new();
    for (index, mut row) in rows.into_iter().enumerate() {
        let mut source = SparseVector::default();
        source.insert(index, 1);
        for (pivot, (other, preimage)) in &image {
            if let Some(&value) = row.0.get(pivot) {
                let factor = modulus - u64::from(value);
                row.add_scaled(other, factor, modulus);
                source.add_scaled(preimage, factor, modulus);
            }
        }
        if let Some((pivot, coefficient)) = row.leading() {
            let inverse = inverse_mod(u64::from(coefficient), modulus);
            row.scale(inverse, modulus);
            source.scale(inverse, modulus);
            image.insert(pivot, (row, source));
        }
    }
    image.into_values().unzip()
}

fn terms(
    space: &PersistentClassSpace,
    preimages: &[SparseVector],
    factors: SparseVector,
    modulus: u64,
) -> Vec<CorrespondenceTerm> {
    let mut source = SparseVector::default();
    for (index, factor) in factors.0 {
        source.add_scaled(&preimages[index], u64::from(factor), modulus);
    }
    let mut terms = source
        .0
        .into_iter()
        .map(|(index, coefficient)| CorrespondenceTerm {
            basis: space.basis[index].id,
            coefficient,
        })
        .collect::<Vec<_>>();
    terms.sort_unstable();
    terms
}

#[cfg(test)]
mod tests;
