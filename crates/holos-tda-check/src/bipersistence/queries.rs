use std::collections::BTreeMap;

use crate::ProofError;
use crate::linear::{Vector, negate, projected_nullspace, quotient_rank};

use super::BipersistenceProofLimits;
use super::claims::Grade;
use super::linear::LinearMap;
use super::module::CheckedModule;

impl CheckedModule {
    pub(crate) fn rectangle_rank(
        &self,
        lower: Grade,
        upper: Grade,
        limits: BipersistenceProofLimits,
    ) -> Result<usize, ProofError> {
        self.validate_comparable(lower, upper)?;
        let grades = (lower.scale..=upper.scale).flat_map(|scale| {
            (lower.density..=upper.density).map(move |density| Grade { scale, density })
        });
        self.query_rank(grades, lower, limits)
    }

    pub(crate) fn region_rank(
        &self,
        grades: &[Grade],
        limits: BipersistenceProofLimits,
    ) -> Result<usize, ProofError> {
        self.validate_region(grades)?;
        self.query_rank(grades.iter().copied(), grades[0], limits)
    }

    fn query_rank(
        &self,
        grades: impl Iterator<Item = Grade> + Clone,
        first: Grade,
        limits: BipersistenceProofLimits,
    ) -> Result<usize, ProofError> {
        let first_node = self.node(first)?;
        let first_rank = first_node.space.rank();
        let mut ambient = 0usize;
        let mut has_zero = false;
        let mut constant = true;
        for grade in grades.clone() {
            let node = self.node(grade)?;
            constant &= node.edges.len() == first_node.edges.len();
            let rank = node.space.rank();
            has_zero |= rank == 0;
            ambient = ambient
                .checked_add(rank)
                .ok_or_else(|| ProofError::new("region direct-sum rank overflows"))?;
            if ambient > limits.max_linear_variables {
                return Err(ProofError::new("region direct-sum rank exceeds its limit"));
            }
        }
        if ambient == 0 {
            return Ok(0);
        }
        if constant {
            // Along each comparability the edge sets are nested. Equal sizes
            // and connectivity imply the same edge set throughout the region.
            return identity_rank(grades, first_rank, limits.max_linear_terms);
        }
        let system = self.region_system(grades, has_zero, limits)?;
        // The canonical map factors through every space of a connected region.
        // A zero space settles the rank, but the coefficient limits still apply.
        if has_zero {
            return Ok(0);
        }
        let images = projected_nullspace(system.equations, ambient, 0..first_rank, self.modulus);
        Ok(quotient_rank(system.relations, images, self.modulus))
    }

    fn region_system(
        &self,
        grades: impl Iterator<Item = Grade>,
        has_zero: bool,
        limits: BipersistenceProofLimits,
    ) -> Result<RegionSystem, ProofError> {
        let mut system = RegionSystem::default();
        let mut positive = BTreeMap::<usize, Vec<Block>>::new();
        let mut empty = BTreeMap::<usize, usize>::new();
        let mut offset = 0;
        for grade in grades {
            let rank = self.node(grade)?.space.rank();
            let upper = Block {
                grade,
                rank,
                offset,
            };
            offset += rank;
            // Earlier grades have no greater scale. Density selects the
            // comparable prefix, and each visited pair costs at least one term.
            for (_, blocks) in positive.range(..=grade.density) {
                for &lower in blocks {
                    system.restrict(self, lower, upper, has_zero, limits)?;
                }
            }
            if rank == 0 {
                *empty.entry(grade.density).or_default() += 1;
            } else {
                // A restriction to a zero space contributes only source terms.
                let count: usize = empty.range(..=grade.density).map(|(_, n)| n).sum();
                let cost = count
                    .checked_mul(rank)
                    .ok_or_else(|| ProofError::new("region coefficient count overflows"))?;
                system.terms = bounded_terms(system.terms, cost, limits.max_linear_terms)?;
                positive.entry(grade.density).or_default().push(upper);
            }
        }
        Ok(system)
    }

    fn validate_region(&self, grades: &[Grade]) -> Result<(), ProofError> {
        if grades.is_empty() || grades.windows(2).any(|pair| pair[0] >= pair[1]) {
            return Err(ProofError::new(
                "bipersistence region grades are not canonical",
            ));
        }
        for &grade in grades {
            self.validate_grade(grade)?;
        }
        if !region_is_connected(grades) {
            return Err(ProofError::new(
                "bipersistence region comparability graph is disconnected",
            ));
        }
        Ok(())
    }
}

fn identity_rank(
    grades: impl Iterator<Item = Grade>,
    rank: usize,
    maximum: usize,
) -> Result<usize, ProofError> {
    // One equation and one relation per basis vector, each with two entries.
    let mut pairs_left = maximum / 4 / rank;
    let mut counts = BTreeMap::<usize, usize>::new();
    for grade in grades {
        let predecessors = counts.range(..=grade.density).map(|(_, n)| n).sum();
        pairs_left = pairs_left
            .checked_sub(predecessors)
            .ok_or_else(|| ProofError::new("region coefficient count exceeds its limit"))?;
        *counts.entry(grade.density).or_default() += 1;
    }
    Ok(rank)
}

fn region_is_connected(grades: &[Grade]) -> bool {
    // Component minima decrease in grade order. Each grade can join a suffix
    // of the earlier components because their scales are at most its scale.
    let mut minima = Vec::new();
    for grade in grades {
        let mut minimum = grade.density;
        while minima
            .last()
            .is_some_and(|&earlier| earlier <= grade.density)
        {
            minimum = minimum.min(minima.pop().expect("component has a minimum"));
        }
        minima.push(minimum);
    }
    minima.len() == 1
}

#[derive(Clone, Copy)]
struct Block {
    grade: Grade,
    offset: usize,
    rank: usize,
}

#[derive(Default)]
struct RegionSystem {
    equations: Vec<Vector>,
    relations: Vec<Vector>,
    terms: usize,
}

impl RegionSystem {
    fn restrict(
        &mut self,
        module: &CheckedModule,
        lower: Block,
        upper: Block,
        has_zero: bool,
        limits: BipersistenceProofLimits,
    ) -> Result<(), ProofError> {
        self.terms = bounded_terms(self.terms, upper.rank, limits.max_linear_terms)?;
        self.terms = bounded_terms(self.terms, lower.rank, limits.max_linear_terms)?;
        if upper.rank == 0 {
            return Ok(());
        }
        let linear = module.map(lower.grade, upper.grade)?;
        for column in &linear.columns {
            // Each coefficient occurs in both the limit and the colimit.
            self.terms = bounded_terms(self.terms, 2 * column.0.len(), limits.max_linear_terms)?;
        }
        if !has_zero {
            self.append(linear, lower.offset, upper.offset, module.modulus);
        }
        Ok(())
    }

    fn append(&mut self, linear: LinearMap, target: usize, source: usize, modulus: u32) {
        let start = self.equations.len();
        self.equations
            .extend((0..linear.target_rank).map(|i| Vector(BTreeMap::from([(target + i, 1)]))));
        for (j, column) in linear.columns.into_iter().enumerate() {
            let mut relation = Vector(BTreeMap::from([(source + j, 1)]));
            for (i, coefficient) in column.0 {
                let value = negate(coefficient, modulus);
                relation.insert(target + i, value, modulus);
                self.equations[start + i].insert(source + j, value, modulus);
            }
            self.relations.push(relation);
        }
    }
}

fn bounded_terms(current: usize, added: usize, maximum: usize) -> Result<usize, ProofError> {
    let next = current
        .checked_add(added)
        .ok_or_else(|| ProofError::new("region coefficient count overflows"))?;
    if next > maximum {
        Err(ProofError::new(
            "region coefficient count exceeds its limit",
        ))
    } else {
        Ok(next)
    }
}

#[cfg(test)]
mod tests {
    use std::collections::VecDeque;

    use super::region_is_connected;
    use crate::bipersistence::claims::Grade;

    fn graph_connected(grades: &[Grade]) -> bool {
        if grades.is_empty() {
            return false;
        }
        let mut reached = vec![false; grades.len()];
        reached[0] = true;
        let mut queue = VecDeque::from([0]);
        while let Some(position) = queue.pop_front() {
            for (other, &grade) in grades.iter().enumerate() {
                if !reached[other]
                    && (grades[position].precedes(grade) || grade.precedes(grades[position]))
                {
                    reached[other] = true;
                    queue.push_back(other);
                }
            }
        }
        reached.into_iter().all(|found| found)
    }

    #[test]
    fn stack_connectivity_matches_the_comparability_graph_for_every_three_by_three_region() {
        let grid = (0..3)
            .flat_map(|scale| (0..3).map(move |density| Grade { scale, density }))
            .collect::<Vec<_>>();
        for mask in 1u16..(1u16 << grid.len()) {
            let grades = grid
                .iter()
                .enumerate()
                .filter_map(|(position, &grade)| {
                    ((mask & (1u16 << position)) != 0).then_some(grade)
                })
                .collect::<Vec<_>>();
            assert_eq!(
                region_is_connected(&grades),
                graph_connected(&grades),
                "grade mask {mask:#05x}: {grades:?}"
            );
        }
    }
}
