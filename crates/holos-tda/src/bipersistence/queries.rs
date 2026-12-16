//! Comparable maps and generalized rectangle-rank queries.

mod covers;
mod reduction;

use crate::{Error, Result};

use super::linear::{LinearMap, checked_term_sum};
use super::{
    Bigrade, BipersistenceLimits, BipersistenceMap, BipersistenceModule, BipersistenceRectangle,
    BipersistenceRegion,
};
use crate::linear::row_rank;

use covers::{RegionMaps, charge_identity_columns};
use reduction::RegionSystem;

impl BipersistenceModule {
    /// Compute the exact map between comparable grades.
    ///
    /// The result composes cover maps. Checked commutative squares make the
    /// result independent of the chosen monotone path.
    pub fn map(&self, lower: Bigrade, upper: Bigrade) -> Result<BipersistenceMap> {
        self.validate_comparable(lower, upper)?;
        if let Some(map) = self.state_map(lower, upper) {
            return Ok(BipersistenceMap {
                lower_grade: lower,
                upper_grade: upper,
                ..map.clone()
            });
        }
        let linear = self.linear_map(lower, upper)?;
        Ok(self.public_map(lower, upper, linear.columns))
    }

    pub(super) fn linear_map(&self, lower: Bigrade, upper: Bigrade) -> Result<LinearMap> {
        self.validate_comparable(lower, upper)?;
        let upper_node = self.node(upper)?;
        let mut composed = LinearMap::identity(upper_node.rank);
        let mut current = upper;
        while current != lower {
            let next = if current.scale() > lower.scale() {
                Bigrade::new(current.scale() - 1, current.density())
            } else {
                Bigrade::new(current.scale(), current.density() - 1)
            };
            self.apply_cover(next, current, &mut composed)?;
            current = next;
        }
        Ok(composed)
    }

    /// Rank of the exact map between comparable grades.
    pub fn map_rank(&self, lower: Bigrade, upper: Bigrade) -> Result<usize> {
        self.validate_comparable(lower, upper)?;
        if self.space_position(lower) == self.space_position(upper) {
            return Ok(self.node(lower)?.rank);
        }
        if let Some(map) = self.state_map(lower, upper) {
            return Ok(map.rank);
        }
        let map = self.linear_map(lower, upper)?;
        Ok(row_rank(map.columns, u64::from(self.modulus)))
    }

    /// Compute the generalized rank of one closed rectangle.
    ///
    /// The value is the rank of the canonical map from the diagram limit to
    /// its colimit. The same value is obtained from the dual homology module.
    pub fn rectangle_rank(&self, rectangle: BipersistenceRectangle) -> Result<usize> {
        self.validate_comparable(rectangle.lower, rectangle.upper)?;
        if self.space_position(rectangle.lower) == self.space_position(rectangle.upper) {
            // Every graph in the rectangle lies between the two corner graphs.
            let scales = rectangle.upper.scale() - rectangle.lower.scale() + 1;
            let densities = rectangle.upper.density() - rectangle.lower.density() + 1;
            // The grid bounds the area. Its square fits in u128.
            let area = scales * densities;
            let rank = self.node(rectangle.lower)?.rank;
            let ambient = area.checked_mul(rank).ok_or_else(region_rank_overflow)?;
            self.check_region_rank_limit(ambient)?;
            let pairs = triangular(scales) * triangular(densities) - area as u128;
            check_constant_terms(rank, pairs, self.limits)?;
            return Ok(rank);
        }
        self.region_rank(&BipersistenceRegion {
            grades: rectangle_grades(rectangle),
        })
    }

    /// Compute the generalized rank of one connected finite region.
    ///
    /// The value is the rank of the canonical map from the diagram limit to
    /// its colimit. Every comparable pair in the induced subposet contributes
    /// its exact module map. A region with a minimum and maximum has the rank
    /// of the map between those grades.
    pub fn region_rank(&self, region: &BipersistenceRegion) -> Result<usize> {
        let grades = region.grades();
        let (ranks, ambient) = self.region_ranks(grades)?;
        if ambient == 0 {
            return Ok(0);
        }
        let state = self.space_position(grades[0]);
        if grades[1..]
            .iter()
            .all(|&grade| self.space_position(grade) == state)
        {
            return self.constant_region_rank(grades, ranks[0]);
        }
        self.mixed_region_rank(grades, &ranks, ambient)
    }

    fn mixed_region_rank(
        &self,
        grades: &[Bigrade],
        ranks: &[usize],
        ambient: usize,
    ) -> Result<usize> {
        let (anchor, &anchor_rank) = ranks
            .iter()
            .enumerate()
            .min_by_key(|&(_, rank)| rank)
            .expect("the region is nonempty");
        let lower = grades[0];
        let upper = grades[grades.len() - 1];
        let extrema = grades
            .iter()
            .all(|&g| lower.precedes(g) && g.precedes(upper));
        let maps = RegionMaps {
            module: self,
            grades,
            ranks,
        };
        if !terms_fit_bound(grades, ranks, ambient, self.limits.max_linear_terms)
            && maps.charge_exact()?
        {
            return Ok(0);
        }
        if anchor_rank == 0 {
            return Ok(0);
        }
        if extrema {
            return self.map_rank(lower, upper);
        }
        RegionSystem::new(ranks, anchor, ambient, self.modulus).rank_from_sweep(&maps)
    }

    fn constant_region_rank(&self, grades: &[Bigrade], rank: usize) -> Result<usize> {
        let all_pairs = triangular(grades.len() - 1);
        if all_pairs.saturating_mul(4 * rank as u128) > self.limits.max_linear_terms as u128 {
            check_constant_terms(rank, comparable_pair_count(grades), self.limits)?;
        }
        Ok(rank)
    }

    fn region_ranks(&self, grades: &[Bigrade]) -> Result<(Vec<usize>, usize)> {
        let mut ranks = Vec::with_capacity(grades.len());
        let mut ambient = 0usize;
        for &grade in grades {
            let rank = self.node(grade)?.rank;
            ambient = ambient.checked_add(rank).ok_or_else(region_rank_overflow)?;
            ranks.push(rank);
        }
        if !connected(grades) {
            return Err(Error::InvalidInput(
                "a bipersistence region must have a connected comparability graph".into(),
            ));
        }
        self.check_region_rank_limit(ambient)?;
        Ok((ranks, ambient))
    }

    fn check_region_rank_limit(&self, ambient: usize) -> Result<()> {
        if ambient > self.limits.max_linear_variables {
            return Err(Error::InvalidInput(format!(
                "region direct-sum rank exceeds the limit {}",
                self.limits.max_linear_variables
            )));
        }
        Ok(())
    }
}

fn region_rank_overflow() -> Error {
    Error::InvalidInput("region direct-sum rank overflows".into())
}

fn triangular(length: usize) -> u128 {
    let length = length as u128;
    length * (length + 1) / 2
}

fn check_constant_terms(rank: usize, pairs: u128, limits: BipersistenceLimits) -> Result<()> {
    if rank == 0 {
        return Ok(());
    }
    let terms_per_pair = 4 * rank as u128;
    let cap = limits.max_linear_terms;
    let complete_pairs = cap as u128 / terms_per_pair;
    if pairs <= complete_pairs {
        return Ok(());
    }
    // Keep the first failing addition in the original coefficient order.
    let charged = (complete_pairs * terms_per_pair) as usize;
    let charged = checked_term_sum(charged, rank, limits)?;
    let charged = checked_term_sum(charged, rank, limits)?;
    charge_identity_columns(charged, rank, limits).map(|_| ())
}

fn comparable_pair_count(grades: &[Bigrade]) -> u128 {
    sum_predecessor_weights(grades, |_| 0, |_, count, _| count)
}

fn terms_fit_bound(grades: &[Bigrade], ranks: &[usize], ambient: usize, cap: usize) -> bool {
    let ambient = ambient as u128;
    let all_pairs = ambient.saturating_mul(grades.len() as u128 - 1 + ambient);
    all_pairs <= cap as u128
        || sum_predecessor_weights(
            grades,
            |i| ranks[i],
            |rank, count, rank_sum| {
                // A pair of ranks a and b costs at most a + b + 2ab terms.
                count
                    .saturating_mul(rank)
                    .saturating_add(rank_sum.saturating_mul(1 + 2 * rank))
            },
        ) <= cap as u128
}

fn sum_predecessor_weights(
    grades: &[Bigrade],
    rank_at: impl Fn(usize) -> usize,
    weight: impl Fn(u128, u128, u128) -> u128,
) -> u128 {
    let mut densities = grades
        .iter()
        .map(|grade| grade.density())
        .collect::<Vec<_>>();
    densities.sort_unstable();
    densities.dedup();
    let mut prefixes = vec![(0usize, 0usize); densities.len()];
    let mut total = 0u128;
    for (i, grade) in grades.iter().enumerate() {
        let rank = rank_at(i);
        let density = densities
            .binary_search(&grade.density())
            .expect("each region density was collected");
        // The Fenwick tree stores earlier grade counts and rank sums.
        let (mut count, mut rank_sum) = (0, 0);
        let mut prefix = density + 1;
        while prefix > 0 {
            count += prefixes[prefix - 1].0;
            rank_sum += prefixes[prefix - 1].1;
            prefix &= prefix - 1;
        }
        total = total.saturating_add(weight(rank as u128, count as u128, rank_sum as u128));
        let mut position = density;
        while position < prefixes.len() {
            prefixes[position].0 += 1;
            prefixes[position].1 += rank;
            position |= position + 1;
        }
    }
    total
}

// A comparable pair connects every grade between its endpoints to at least
// one endpoint. Components are therefore contiguous in lexicographic order.
// A cut separates components exactly when no density on the left is at most
// a density on the right.
fn connected(grades: &[Bigrade]) -> bool {
    let mut prefix_min = Vec::with_capacity(grades.len());
    let mut minimum = usize::MAX;
    for grade in grades {
        prefix_min.push(minimum);
        minimum = minimum.min(grade.density());
    }
    let mut maximum = 0;
    for i in (1..grades.len()).rev() {
        maximum = maximum.max(grades[i].density());
        if prefix_min[i] > maximum {
            return false;
        }
    }
    true
}

fn rectangle_grades(rectangle: BipersistenceRectangle) -> Vec<Bigrade> {
    let mut grades = Vec::new();
    for scale in rectangle.lower.scale()..=rectangle.upper.scale() {
        for density in rectangle.lower.density()..=rectangle.upper.density() {
            grades.push(Bigrade::new(scale, density));
        }
    }
    grades
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn term_bound_counts_only_strict_comparable_pairs() {
        let grades = [(0, 2), (2, 0), (2, 1), (2, 2), (4, 1)]
            .map(|(scale, density)| Bigrade::new(scale, density));
        // Six comparable pairs of rank two each cost at most twelve terms.
        assert!(terms_fit_bound(&grades, &[2; 5], 10, 72));
        assert!(!terms_fit_bound(&grades, &[2; 5], 10, 71));
    }

    #[test]
    fn constant_term_charging_preserves_the_first_error() {
        let pairs = usize::MAX as u128 / 4 + 1;
        let mut limits = BipersistenceLimits {
            max_linear_terms: usize::MAX - 2,
            ..BipersistenceLimits::default()
        };
        assert!(
            check_constant_terms(1, pairs, limits)
                .unwrap_err()
                .to_string()
                .contains("coefficient count exceeds the limit")
        );
        limits.max_linear_terms += 1;
        assert!(
            check_constant_terms(1, pairs, limits)
                .unwrap_err()
                .to_string()
                .contains("coefficient count overflows")
        );
    }
}
