use std::collections::BTreeMap;
use std::ops::ControlFlow;

use crate::Result;
use crate::bipersistence::linear::negate;
use crate::linear::{SparseVector, extend};

use super::covers::{RegionMap, RegionMaps, visit_induced_covers};

pub(super) struct RegionSystem {
    blocks: Vec<NodeBlock>,
    equations: BTreeMap<usize, SparseVector>,
    relations: BTreeMap<usize, SparseVector>,
    anchor_offset: usize,
    anchor_rank: usize,
    modulus: u32,
}

#[derive(Clone, Copy)]
struct NodeBlock {
    equation: usize,
    relation: usize,
    rank: usize,
}

impl RegionSystem {
    pub(super) fn new(ranks: &[usize], anchor: usize, ambient: usize, modulus: u32) -> Self {
        let anchor_rank = ranks[anchor];
        let anchor_offset = ambient - anchor_rank;
        Self {
            blocks: node_blocks(ranks, anchor, anchor_offset),
            equations: BTreeMap::new(),
            relations: BTreeMap::new(),
            anchor_offset,
            anchor_rank,
            modulus,
        }
    }

    pub(super) fn rank_from_sweep(mut self, maps: &RegionMaps<'_>) -> Result<usize> {
        let result = visit_induced_covers(maps.grades, |lower, upper| {
            let map = maps.map(lower, upper)?;
            if map.is_zero() {
                return Ok(ControlFlow::Break(()));
            }
            self.add_cover(lower, upper, &map);
            Ok(ControlFlow::Continue(()))
        })?;
        Ok(if result.is_break() { 0 } else { self.rank() })
    }

    fn add_cover(&mut self, lower: usize, upper: usize, map: &RegionMap<'_>) {
        let source = self.blocks[upper];
        let target = self.blocks[lower];
        let mut equations = coordinate_rows(target.equation, target.rank);
        let mut relations = coordinate_rows(source.relation, source.rank);
        map.for_each_term(source.rank, |j, i, coefficient| {
            let value = negate(coefficient, self.modulus);
            equations[i].insert(source.equation + j, value);
            relations[j].insert(target.relation + i, value);
        });
        // Along a chain of covers the equations compose and the relations telescope.
        let modulus = u64::from(self.modulus);
        extend(&mut self.equations, equations, modulus);
        extend(&mut self.relations, relations, modulus);
    }

    fn rank(mut self) -> usize {
        // The anchor is last, so these pivots span the intersections with it.
        let constraints = self.equations.split_off(&self.anchor_offset);
        let killed = self.relations.split_off(&self.anchor_offset);
        drop((self.equations, self.relations));
        anchor_image_rank(
            self.anchor_rank,
            constraints,
            killed,
            u64::from(self.modulus),
        )
    }
}

fn node_blocks(ranks: &[usize], anchor: usize, anchor_offset: usize) -> Vec<NodeBlock> {
    let mut offset = 0;
    ranks
        .iter()
        .enumerate()
        .map(|(i, &rank)| {
            if i == anchor {
                return NodeBlock {
                    equation: anchor_offset,
                    relation: anchor_offset,
                    rank,
                };
            }
            let block = NodeBlock {
                equation: offset,
                relation: anchor_offset - offset - rank,
                rank,
            };
            offset += rank;
            block
        })
        .collect()
}

fn coordinate_rows(offset: usize, rank: usize) -> Vec<SparseVector> {
    (offset..offset + rank)
        .map(|position| SparseVector(BTreeMap::from([(position, 1)])))
        .collect()
}

fn anchor_image_rank(
    dimension: usize,
    constraints: BTreeMap<usize, SparseVector>,
    killed: BTreeMap<usize, SparseVector>,
    modulus: u64,
) -> usize {
    let projected = dimension - constraints.len();
    if projected == 0 || killed.len() == dimension {
        return 0;
    }
    if constraints.is_empty() || killed.is_empty() {
        return projected - killed.len();
    }
    let paired = pairing_rank(constraints.values(), killed.values(), modulus);
    // The limit projects to the constraint kernel. Subtract the part of
    // the killed subspace in that kernel to obtain the rank in the colimit.
    projected - (killed.len() - paired)
}

fn pairing_rank<'a>(
    constraints: impl Iterator<Item = &'a SparseVector>,
    killed: impl Iterator<Item = &'a SparseVector>,
    modulus: u64,
) -> usize {
    let mut transpose = BTreeMap::<usize, SparseVector>::new();
    for (index, row) in killed.enumerate() {
        for (&position, &coefficient) in &row.0 {
            transpose
                .entry(position)
                .or_default()
                .insert(index, coefficient);
        }
    }
    let rows = constraints.map(|constraint| {
        let mut row = SparseVector::default();
        for (&position, &coefficient) in &constraint.0 {
            if let Some(column) = transpose.get(&position) {
                row.add_scaled(column, u64::from(coefficient), modulus);
            }
        }
        row
    });
    let mut span = BTreeMap::new();
    extend(&mut span, rows, modulus);
    span.len()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rank_with_killed_coordinate(position: usize) -> usize {
        let mut system = RegionSystem::new(&[2, 2], 0, 4, 47);
        extend(
            &mut system.equations,
            [
                SparseVector(BTreeMap::from([(0, 1), (2, 2)])),
                SparseVector(BTreeMap::from([(0, 1)])),
            ],
            47,
        );
        extend(
            &mut system.relations,
            [
                SparseVector(BTreeMap::from([(0, 1), (position, 3)])),
                SparseVector(BTreeMap::from([(0, 1)])),
            ],
            47,
        );
        system.rank()
    }

    #[test]
    fn anchor_rows_pair_over_an_odd_prime() {
        assert_eq!(rank_with_killed_coordinate(2), 1);
        assert_eq!(rank_with_killed_coordinate(3), 0);
    }
}
