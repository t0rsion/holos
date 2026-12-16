//! Stop H2 and H3 when all later inclusions preserve those groups.

use crate::adjacency::Rows;
use crate::distances::Distances;
use crate::field::Coeffs;

use super::Engine;
use super::dim0::EdgeKey;

impl<C: Coeffs, D: Distances> Engine<'_, C, D> {
    pub(super) fn limit_higher_dimensions(&mut self) {
        if !matches!(self.max_dim, 2 | 3) || !self.params.use_adjacency_rows {
            return;
        }
        let Some(edges) = self.edge_order.as_mut() else {
            return;
        };
        // Two bit matrices and two vertex arrays must fit the edge order.
        if self.n.saturating_mul(self.n.div_ceil(64) + 1) > edges.len() {
            return;
        }
        let base = prefix_length(self.n, edges).unwrap_or(edges.len());
        let keep = super::links::link_prefix(self.n, &edges[..base], self.max_dim - 1);
        if keep < edges.len() {
            // H1 pivots above the cutoff cannot clear a triangle through it.
            // Assembly and cofacet enumeration must stop at the same level.
            edges.truncate(keep);
            self.effective_threshold = edges[keep - 1].diameter();
        }
    }
}

fn prefix_length(n: usize, edges: &[EdgeKey]) -> Option<usize> {
    let (root, radius) = center(n, edges)?;
    let mut keep = edges.partition_point(|edge| edge.diameter() <= radius);
    // Below one quarter density, testing missing edges can dominate assembly.
    if edges[0].diameter() == radius || keep < n.saturating_mul(n - 1) / 8 {
        return Some(keep);
    }
    let through_radius = &edges[..keep];
    let rank = removal_order(n, through_radius, root);
    let mut parents = Parents::new(&rank, through_radius)?;
    for group in through_radius.chunk_by(EdgeKey::same_diameter).rev() {
        if keep == group.len() || !parents.remove_group(group, &rank) {
            break;
        }
        keep -= group.len();
    }
    Some(keep)
}

/// The first vertex of full degree is a cone point from this radius on.
fn center(n: usize, edges: &[EdgeKey]) -> Option<(usize, f64)> {
    let mut degree = vec![0; n];
    for &edge in edges {
        for v in edge.vertices() {
            degree[v] += 1;
            if degree[v] == n - 1 {
                return Some((v, edge.diameter()));
            }
        }
    }
    None
}

/// Remove the farthest vertices first and leave the center last.
fn removal_order(n: usize, edges: &[EdgeKey], root: usize) -> Vec<usize> {
    let mut rank = vec![n - 1; n];
    let mut next = n - 1;
    for &edge in edges {
        let [u, v] = edge.vertices();
        if u == root || v == root {
            next -= 1;
            rank[if u == root { v } else { u }] = next;
        }
    }
    rank
}

fn ranked(edge: EdgeKey, rank: &[usize]) -> (usize, usize) {
    let [a, b] = edge.vertices().map(|v| rank[v]);
    (a.min(b), a.max(b))
}

/// A later vertex p can replace x if its closed neighborhood contains x
/// and every later neighbor of x from the cutoff through the radius.
/// Adding p to any remaining clique through x still gives a clique.
struct Parents {
    // Row y contains y and its current neighbors earlier than y.
    earlier: Rows,
    // Row p contains the earlier vertices that p can still replace.
    eligible: Rows,
    count: Vec<usize>,
}

impl Parents {
    fn new(rank: &[usize], edges: &[EdgeKey]) -> Option<Self> {
        let n = rank.len();
        let mut eligible = Rows::new(n);
        let mut count = vec![0; n];
        for &edge in edges {
            let (x, p) = ranked(edge, rank);
            eligible.flip(p, x);
            count[x] += 1;
        }
        let mut earlier = eligible.clone();
        for y in 0..n {
            earlier.flip(y, y);
        }
        let mut parents = Self {
            earlier,
            eligible,
            count,
        };
        for p in 1..n {
            for y in 0..p {
                let missing = parents.earlier.row(p)[y / 64] & (1 << (y % 64)) == 0;
                if missing && !parents.exclude(p, y) {
                    return None;
                }
            }
        }
        Some(parents)
    }

    fn remove_group(&mut self, group: &[EdgeKey], rank: &[usize]) -> bool {
        // Only strictly shorter edges can invalidate a parent below this tie.
        let mut pairs = group.iter().map(|&edge| ranked(edge, rank));
        for (x, p) in pairs.clone() {
            self.earlier.flip(p, x);
        }
        pairs.all(|(x, p)| self.exclude(x, p))
    }

    fn exclude(&mut self, p: usize, y: usize) -> bool {
        self.exclude_from(p, y) && self.exclude_from(y, p)
    }

    /// Without py, p loses y itself and all earlier neighbors of y.
    fn exclude_from(&mut self, p: usize, y: usize) -> bool {
        for word in 0..=p.min(y) / 64 {
            let mut lost = self.eligible.row(p)[word] & self.earlier.row(y)[word];
            while lost != 0 {
                let x = word * 64 + lost.trailing_zeros() as usize;
                self.eligible.flip(p, x);
                self.count[x] -= 1;
                if self.count[x] == 0 {
                    return false;
                }
                lost &= lost - 1;
            }
        }
        true
    }
}

#[cfg(test)]
#[path = "tests/cutoff.rs"]
mod tests;
