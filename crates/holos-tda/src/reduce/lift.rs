//! Extend up to two H2 classes over F2 through a suffix with no H2 births.

use crate::Diagram;
use crate::adjacency::Rows;
use crate::distances::Distances;
use crate::field::{Coeffs, Z2};

use super::dim0::EdgeKey;
use super::model::Capture;
use super::{Engine, Pivots};

impl<C: Coeffs + Sync, D: Distances + Sync> Engine<'_, C, D> {
    pub(super) fn try_h2_lift(&self, pivots: &Pivots) -> Option<Diagram> {
        if self.max_dim != 2 || self.ops.modulus() != 2 || !self.params.use_adjacency_rows {
            return None;
        }
        let edges = self.edge_order.as_deref()?;
        let budget = edges.len().saturating_mul(8).min(8 << 20);
        Cocycle::row_limit(self.n, budget)?;
        // Connected or empty links make restriction on H^2 injective.
        let cut = super::links::link_prefix(self.n, edges, 0);
        if cut > edges.len() / 2 {
            return None;
        }
        let params = self
            .params
            .clone()
            .with_threads(1)
            .with_threshold(edges[cut - 1].diameter());
        let prefix = Engine::new(self.dist, &params, Z2).ok()?;
        prefix.extend_h2(edges, cut, pivots, budget)
    }
}

impl<D: Distances + Sync> Engine<'_, Z2, D> {
    fn extend_h2(
        &self,
        edges: &[EdgeKey],
        cut: usize,
        pivots: &Pivots,
        budget: usize,
    ) -> Option<Diagram> {
        let mut diagram = Diagram::default();
        let mut seeds = [Vec::new(), Vec::new()];
        let columns = self.assemble_h2_from_edges(&edges[..cut], pivots);
        self.reduce_dimension_impl(
            &columns,
            2,
            pivots,
            &mut diagram,
            Capture::EssentialZ2(seeds.iter_mut()),
        );
        drop(columns);
        let mut live = diagram.bars.iter_mut().filter(|bar| bar.is_essential());
        let Some(young) = live.next() else {
            return Some(diagram);
        };
        let old = live.next();
        if live.next().is_some() {
            return None;
        }

        let death = |a: &[u64], b: &[u64]| {
            let mut vertices = Vec::new();
            let triangles = a.iter().chain(b).map(|&i| {
                self.bt.unrank(i, 2, self.n, &mut vertices);
                [vertices[0], vertices[1], vertices[2]]
            });
            lift(self.n, edges, cut, triangles, budget)
        };
        // Reduction visits births in descending order. The younger cocycle
        // restricts to zero before its birth. Either the older cocycle or
        // its sum with the younger one can carry the older interval.
        let [y, o] = &seeds;
        young.death = death(y, &[])?;
        if let Some(old) = old {
            old.death = death(o, &[])?;
            // Liftable classes form nested subspaces. The sum can outlive
            // both summands only if they fail at the same level.
            if old.death == young.death && old.death.is_finite() {
                old.death = death(y, o)?;
            }
        }
        Some(diagram)
    }
}

/// Lift one F2 cocycle through the suffix in edge order.
///
/// The caller certifies that each suffix link is empty or connected.
/// The budget counts u64 words in the temporary buffers.
fn lift(
    n: usize,
    edges: &[EdgeKey],
    cut: usize,
    triangles: impl Iterator<Item = [usize; 3]>,
    budget: usize,
) -> Option<f64> {
    let (prefix, suffix) = edges.split_at_checked(cut)?;
    if suffix.is_empty() {
        return Some(f64::INFINITY);
    }
    let words = n.div_ceil(64);
    let mut x = Cocycle::new(n, words, budget)?;
    for [u, v, w] in triangles {
        x.toggle(u, v, w)?;
    }
    let mut graph = EdgeKey::closed_rows(n, prefix);
    let mut link = Link {
        blocks: vec![Block::default(); words],
        // An average of 64 probes per edge permits O(n) word operations per edge.
        probes: edges.len().saturating_mul(u64::BITS as usize),
    };
    for &edge in suffix {
        let [u, v] = edge.vertices();
        if !link.extend(&graph, &mut x, u, v)? {
            return Some(edge.diameter());
        }
        graph.set(u, v);
    }
    Some(f64::INFINITY)
}

struct Cocycle {
    active: Rows,
    offsets: Vec<u32>,
    bits: Vec<u64>,
    words: usize,
    limit: usize,
}

impl Cocycle {
    fn row_limit(n: usize, budget: usize) -> Option<usize> {
        let words = n.div_ceil(64);
        let pairs = n.checked_mul(n.checked_sub(1)?)? / 2;
        // Closed adjacency, active pairs, link masks, and two offsets per word.
        let masks = (2 * n + 3).checked_mul(words)?;
        let available = budget.checked_sub(masks)?.checked_sub(pairs.div_ceil(2))?;
        let limit = available
            .min((pairs + 1).saturating_mul(words))
            .min(u32::MAX as usize);
        (limit >= 4 * words).then_some(limit)
    }

    fn new(n: usize, words: usize, budget: usize) -> Option<Self> {
        let limit = Self::row_limit(n, budget)?;
        let pairs = n * (n - 1) / 2;
        let mut bits = Vec::new();
        bits.try_reserve_exact(limit).ok()?;
        // All pairs outside the support share the zero row.
        bits.resize(words, 0);
        Some(Self {
            active: Rows::new(n),
            offsets: vec![0; pairs],
            bits,
            words,
            limit,
        })
    }

    fn pair(a: usize, b: usize) -> usize {
        let v = a.max(b);
        v * (v - 1) / 2 + a.min(b)
    }

    fn row(&self, a: usize, b: usize) -> &[u64] {
        let start = self.offsets[Self::pair(a, b)] as usize;
        &self.bits[start..start + self.words]
    }

    fn toggle(&mut self, u: usize, v: usize, w: usize) -> Option<()> {
        for (a, b, c) in [(u, v, w), (v, w, u), (w, u, v)] {
            let offset = &mut self.offsets[Self::pair(a, b)];
            if *offset == 0 {
                let end = self.bits.len() + self.words;
                if end > self.limit {
                    return None;
                }
                *offset = self.bits.len() as u32;
                self.bits.resize(end, 0);
                self.active.set(a, b);
            }
            self.bits[*offset as usize + c / 64] ^= 1 << (c % 64);
        }
        Some(())
    }
}

#[derive(Clone, Copy, Default)]
struct Block {
    remaining: u64,
    seen: u64,
    ones: u64,
}

struct Link {
    blocks: Vec<Block>,
    probes: usize,
}

impl Link {
    fn extend(&mut self, graph: &Rows, x: &mut Cocycle, u: usize, v: usize) -> Option<bool> {
        let mut root = None;
        for (k, block) in self.blocks.iter_mut().enumerate() {
            block.remaining = graph.row(u)[k] & graph.row(v)[k];
            let active = block.remaining & (x.active.row(u)[k] | x.active.row(v)[k]);
            if active != 0 && root.is_none() {
                root = Some(64 * k + active.trailing_zeros() as usize);
            }
        }
        // If no incident pair carries a triangle, all new labels can be zero.
        if let Some(root) = root {
            self.seed(graph, x, u, v, root);
            if !self.solve(graph, x, u, v)? {
                return Some(false);
            }
            self.save(x, u, v)?;
        }
        Some(true)
    }

    fn seed(&mut self, graph: &Rows, x: &Cocycle, u: usize, v: usize, root: usize) {
        let a = x.row(u, root);
        let b = x.row(v, root);
        // Set y(root) = 0. For every link triangle through root, the two old
        // tetrahedra imply the equation on the edge opposite root.
        for (k, block) in self.blocks.iter_mut().enumerate() {
            block.seen = block.remaining & graph.row(root)[k];
            block.ones = block.seen & (a[k] ^ b[k]);
            block.remaining ^= block.seen;
        }
    }

    fn solve(&mut self, graph: &Rows, x: &Cocycle, u: usize, v: usize) -> Option<bool> {
        loop {
            let mut left = 0;
            let mut progress = false;
            for k in 0..self.blocks.len() {
                let before = self.blocks[k].remaining;
                let mut pending = before;
                self.probes = self.probes.checked_sub(pending.count_ones() as usize)?;
                while pending != 0 {
                    let w = 64 * k + pending.trailing_zeros() as usize;
                    if !self.assign(graph.row(w), x.row(u, w), x.row(v, w), w) {
                        return Some(false);
                    }
                    pending &= pending - 1;
                }
                let rest = self.blocks[k].remaining;
                progress |= rest != before;
                left |= rest;
            }
            if left == 0 {
                return Some(true);
            }
            if !progress {
                return None;
            }
        }
    }

    fn assign(&mut self, neighbors: &[u64], a: &[u64], b: &[u64], w: usize) -> bool {
        let (mut zero, mut one) = (0, 0);
        // Every seen neighbor z forces y(w) = y(z) + x(uwz) + x(vwz).
        for (k, block) in self.blocks.iter().enumerate() {
            let known = block.seen & neighbors[k];
            let labels = block.ones ^ a[k] ^ b[k];
            one |= known & labels;
            zero |= known & !labels;
        }
        if one != 0 && zero != 0 {
            return false;
        }
        if one | zero != 0 {
            let block = &mut self.blocks[w / 64];
            let bit = 1 << (w % 64);
            block.remaining ^= bit;
            block.seen |= bit;
            if one != 0 {
                block.ones |= bit;
            }
        }
        true
    }

    fn save(&self, x: &mut Cocycle, u: usize, v: usize) -> Option<()> {
        // Complementing every label adds the coboundary of uv.
        let mut ones = 0;
        let mut zeros = 0;
        for block in &self.blocks {
            ones += block.ones.count_ones();
            zeros += (block.seen ^ block.ones).count_ones();
        }
        for (k, block) in self.blocks.iter().enumerate() {
            let mut mask = block.ones;
            if ones > zeros {
                mask ^= block.seen;
            }
            while mask != 0 {
                x.toggle(u, v, 64 * k + mask.trailing_zeros() as usize)?;
                mask &= mask - 1;
            }
        }
        Some(())
    }
}

#[cfg(test)]
#[path = "tests/lift.rs"]
mod tests;
