//! Shorten the H2 or H3 sweep when later edge inclusions preserve homology.

use crate::adjacency::Rows;

use super::dim0::EdgeKey;

/// Find a suffix of empty links or links with vanishing reduced homology.
///
/// Adding uv joins it to every clique in the common neighbor graph.
/// The relative chains are the augmented chains of this link shifted up
/// two degrees. Vanishing through degree d in the link preserves H2
/// through H(d + 1) and rules out new classes in H(d + 2).
pub(super) fn link_prefix(n: usize, edges: &[EdgeKey], d: usize) -> usize {
    let mut keep = edges.len();
    if keep < 2 || edges[0].same_diameter(&edges[keep - 1]) {
        return keep;
    }
    let words = n.div_ceil(64);
    // Closed rows include the candidate itself in a cone test.
    let mut graph = EdgeKey::closed_rows(n, edges);
    let mut masks = vec![0; (d + 2) * words];
    let (link, scratch) = masks.split_at_mut(words);
    // Each probe scans a bounded number of rows. A single difficult link
    // can spend at most a linear number of probes.
    let mut budget = 8usize.saturating_mul(keep);
    let per_edge = 8usize.saturating_mul(n);
    for group in edges.chunk_by(EdgeKey::same_diameter).rev() {
        if keep == group.len() {
            break;
        }
        for edge in group.iter().rev() {
            // Refine the tie one edge at a time. Only a complete group can go.
            let [u, v] = edge.vertices();
            graph.flip(u, v);
            graph.flip(v, u);
            intersect(link, graph.row(u), graph.row(v));
            // An empty link adds only the edge, so it can change H0 and H1.
            if link.iter().all(|&word| word == 0) {
                continue;
            }
            let allowance = budget.min(per_edge);
            let mut proof = Proof {
                graph: &graph,
                budget: allowance,
            };
            if !proof.acyclic_through(link, scratch, d) {
                return keep;
            }
            budget -= allowance - proof.budget;
        }
        keep -= group.len();
    }
    keep
}

fn intersect(out: &mut [u64], a: &[u64], b: &[u64]) {
    for ((word, &x), &y) in out.iter_mut().zip(a).zip(b) {
        *word = x & y;
    }
}

fn first(words: impl Iterator<Item = u64>) -> Option<usize> {
    words
        .enumerate()
        .find_map(|(k, word)| (word != 0).then(|| k * 64 + word.trailing_zeros() as usize))
}

struct Proof<'a> {
    graph: &'a Rows,
    budget: usize,
}

impl Proof<'_> {
    fn charge(&mut self) -> bool {
        if self.budget == 0 {
            return false;
        }
        self.budget -= 1;
        true
    }

    /// Prove nonemptiness and vanishing reduced homology through degree d.
    fn acyclic_through(&mut self, set: &mut [u64], scratch: &mut [u64], d: usize) -> bool {
        let Some(mut p) = first(set.iter().copied()) else {
            return false;
        };
        if d == 0 {
            return self.connected(p, set, scratch);
        }
        let (candidates, lower) = scratch.split_at_mut(set.len());
        candidates.copy_from_slice(set);
        while self.charge() {
            let row = self.graph.row(p);
            let Some(x) = first(set.iter().zip(row).map(|(&s, &r)| s & !r)) else {
                return true;
            };
            // A cone point must cover x. This intersection removes p.
            for (word, &mask) in candidates.iter_mut().zip(self.graph.row(x)) {
                *word &= mask;
            }
            let Some(next) = first(candidates.iter().copied()) else {
                return self.peel(p, set, candidates, lower, d);
            };
            p = next;
        }
        false
    }

    /// Keep the closed star of p. Restoring each deleted vertex attaches
    /// a cone along a link with zero reduced homology through degree d - 1.
    fn peel(
        &mut self,
        p: usize,
        set: &mut [u64],
        link: &mut [u64],
        lower: &mut [u64],
        d: usize,
    ) -> bool {
        let graph = self.graph;
        let center = graph.row(p);
        loop {
            let mut deferred = false;
            let mut changed = false;
            for k in 0..set.len() {
                let mut outside = set[k] & !center[k];
                while outside != 0 {
                    if !self.charge() {
                        return false;
                    }
                    let bit = outside.trailing_zeros() as usize;
                    outside &= outside - 1;
                    set[k] ^= 1 << bit;
                    intersect(link, set, self.graph.row(k * 64 + bit));
                    if self.acyclic_through(link, lower, d - 1) {
                        changed = true;
                    } else {
                        set[k] |= 1 << bit;
                        deferred = true;
                    }
                }
            }
            if !changed || !deferred {
                return !deferred;
            }
        }
    }

    fn connected(&mut self, root: usize, unseen: &mut [u64], pending: &mut [u64]) -> bool {
        pending.fill(0);
        let mut x = root;
        while self.charge() {
            let mut left = 0;
            let row = self.graph.row(x);
            for ((rest, queue), &mask) in unseen.iter_mut().zip(&mut *pending).zip(row) {
                *queue |= *rest & mask;
                *rest &= !mask;
                left |= *rest;
            }
            if left == 0 {
                return true;
            }
            pending[x / 64] &= !(1 << (x % 64));
            let Some(next) = first(pending.iter().copied()) else {
                return false;
            };
            x = next;
        }
        false
    }
}

#[cfg(test)]
#[path = "tests/links.rs"]
mod tests;
