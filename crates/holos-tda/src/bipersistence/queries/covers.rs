use std::collections::{BTreeMap, BTreeSet};
use std::ops::ControlFlow;

use crate::Result;
use crate::linear::SparseVector;

use super::checked_term_sum;
use super::{Bigrade, BipersistenceLimits, BipersistenceMap, BipersistenceModule, LinearMap};

pub(super) struct RegionMaps<'a> {
    pub(super) module: &'a BipersistenceModule,
    pub(super) grades: &'a [Bigrade],
    pub(super) ranks: &'a [usize],
}

impl RegionMaps<'_> {
    /// Charge each comparable pair with a positive rank at either end.
    pub(super) fn charge_exact(&self) -> Result<bool> {
        let mut terms = 0;
        let mut has_zero = false;
        visit_charged_pairs(self.grades, self.ranks, |lower, upper| {
            let map = self.map(lower, upper)?;
            terms = map.charge(
                terms,
                self.ranks[upper],
                self.ranks[lower],
                self.module.limits,
            )?;
            has_zero |= map.is_zero();
            Ok(())
        })?;
        Ok(has_zero)
    }

    pub(super) fn map(&self, lower: usize, upper: usize) -> Result<RegionMap<'_>> {
        if self.ranks[lower] == 0 || self.ranks[upper] == 0 {
            return Ok(RegionMap::Zero);
        }
        let module = self.module;
        let (lower, upper) = (self.grades[lower], self.grades[upper]);
        if module.space_position(upper) == module.space_position(lower) {
            return Ok(RegionMap::Identity);
        }
        if let Some(map) = module.state_map(lower, upper) {
            return Ok(RegionMap::Checked(map));
        }
        Ok(RegionMap::Composed(module.linear_map(lower, upper)?))
    }
}

fn visit_charged_pairs(
    grades: &[Bigrade],
    ranks: &[usize],
    mut visit: impl FnMut(usize, usize) -> Result<()>,
) -> Result<()> {
    let (mut zero, mut positive): (BTreeSet<_>, BTreeSet<_>) = grades
        .iter()
        .enumerate()
        .map(|(i, grade)| (grade.density(), i))
        .partition(|&(_, i)| ranks[i] == 0);
    let mut uppers = Vec::new();
    for (lower, grade) in grades.iter().enumerate() {
        // Later grades have at least this scale, so density decides comparability.
        let key = (grade.density(), lower);
        uppers.clear();
        if ranks[lower] == 0 {
            zero.remove(&key);
        } else {
            positive.remove(&key);
            uppers.extend(zero.range(key..).map(|&(_, upper)| upper));
        }
        uppers.extend(positive.range(key..).map(|&(_, upper)| upper));
        // The first failing addition determines whether the count overflows.
        uppers.sort_unstable();
        for &upper in &uppers {
            visit(lower, upper)?;
        }
    }
    Ok(())
}

pub(super) fn visit_induced_covers(
    grades: &[Bigrade],
    mut visit: impl FnMut(usize, usize) -> Result<ControlFlow<()>>,
) -> Result<ControlFlow<()>> {
    let mut latest = BTreeMap::<usize, usize>::new();
    for (upper, grade) in grades.iter().enumerate() {
        let mut best_scale = None;
        let last_scale = grades[upper.saturating_sub(1)].scale();
        for &lower in latest
            .range(..=grade.density())
            .rev()
            .map(|(_, position)| position)
        {
            // At each density, the latest grade dominates earlier ones.
            // A candidate at greater density dominates any smaller scale.
            let scale = grades[lower].scale();
            if best_scale.is_some_and(|best| scale <= best) {
                continue;
            }
            if visit(lower, upper)?.is_break() {
                return Ok(ControlFlow::Break(()));
            }
            if scale == last_scale {
                break;
            }
            best_scale = Some(scale);
        }
        latest.insert(grade.density(), upper);
    }
    Ok(ControlFlow::Continue(()))
}

pub(super) enum RegionMap<'a> {
    Zero,
    Identity,
    Checked(&'a BipersistenceMap),
    Composed(LinearMap),
}

impl RegionMap<'_> {
    pub(super) fn is_zero(&self) -> bool {
        match self {
            Self::Zero => true,
            Self::Identity => false,
            Self::Checked(map) => map.rank == 0,
            Self::Composed(map) => map.columns.iter().all(SparseVector::is_zero),
        }
    }

    fn charge(
        &self,
        terms: usize,
        source_rank: usize,
        target_rank: usize,
        limits: BipersistenceLimits,
    ) -> Result<usize> {
        let terms = checked_term_sum(terms, source_rank, limits)?;
        let terms = checked_term_sum(terms, target_rank, limits)?;
        match self {
            Self::Zero => Ok(terms),
            Self::Identity => charge_identity_columns(terms, source_rank, limits),
            Self::Checked(map) => {
                charge_columns(terms, map.columns.iter().map(|c| c.image.len()), limits)
            }
            Self::Composed(map) => {
                charge_columns(terms, map.columns.iter().map(|c| c.0.len()), limits)
            }
        }
    }

    pub(super) fn for_each_term(
        &self,
        source_rank: usize,
        mut visit: impl FnMut(usize, usize, u32),
    ) {
        match self {
            Self::Zero => {}
            Self::Identity => {
                for position in 0..source_rank {
                    visit(position, position, 1);
                }
            }
            Self::Checked(map) => {
                for (source, column) in map.columns.iter().enumerate() {
                    for term in &column.image {
                        visit(source, term.basis_index, term.coefficient);
                    }
                }
            }
            Self::Composed(map) => {
                for (source, column) in map.columns.iter().enumerate() {
                    for (&target, &coefficient) in &column.0 {
                        visit(source, target, coefficient);
                    }
                }
            }
        }
    }
}

pub(super) fn charge_identity_columns(
    terms: usize,
    rank: usize,
    limits: BipersistenceLimits,
) -> Result<usize> {
    let complete = rank.min((limits.max_linear_terms - terms) / 2);
    let charged = terms + 2 * complete;
    if complete == rank {
        Ok(charged)
    } else {
        checked_term_sum(charged, 2, limits)
    }
}

fn charge_columns(
    terms: usize,
    mut lengths: impl Iterator<Item = usize>,
    limits: BipersistenceLimits,
) -> Result<usize> {
    lengths.try_fold(terms, |total, length| {
        checked_term_sum(total, 2 * length, limits)
    })
}

#[cfg(test)]
mod tests;
