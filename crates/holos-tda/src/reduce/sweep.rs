use crate::adjacency::Rows;
use crate::distances::Distances;
use crate::field::{Coeffs, Entry, HeapEntry};
use crate::simplex::Simplex;

use super::dim0::EdgeKey;
use super::{ColumnScratch, Engine};

/// Plane i stores bit i of the directed coefficient x(u,v) = -x(v,u).
struct Cochain {
    planes: Vec<Rows>,
    p: u64,
}

impl Cochain {
    fn get(&self, u: usize, v: usize) -> u64 {
        self.planes.iter().rev().fold(0, |value, plane| {
            (value << 1) | ((plane.row(u)[v / 64] >> (v % 64)) & 1)
        })
    }

    fn add(&mut self, u: usize, v: usize, c: u64) {
        if self.p == 2 {
            self.planes[0].flip(u, v);
            self.planes[0].flip(v, u);
            return;
        }
        let old = self.get(u, v);
        let new = (old + c) % self.p;
        let forward = old ^ new;
        let reverse = ((self.p - old) % self.p) ^ ((self.p - new) % self.p);
        for (i, plane) in self.planes.iter_mut().enumerate() {
            if forward >> i & 1 != 0 {
                plane.flip(u, v);
            }
            if reverse >> i & 1 != 0 {
                plane.flip(v, u);
            }
        }
    }

    /// Test 64 triangles for x(u,w) - x(v,w) != c modulo p.
    fn nonzero(&self, u: usize, v: usize, c: u64, word: usize) -> u64 {
        let mut pairs = self
            .planes
            .iter()
            .map(|plane| (plane.row(u)[word], plane.row(v)[word]));
        if self.p == 2 {
            let (x, y) = pairs.next().unwrap();
            return x ^ y ^ c.wrapping_neg();
        }
        if c == 0 {
            return pairs.fold(0, |mask, (x, y)| mask | (x ^ y));
        }
        // A difference lies strictly between -p and p. Its only possible
        // integer matches are c and c - p. The final borrow is the sign bit.
        let wrapped = c.wrapping_sub(self.p);
        let mut borrow = 0;
        let (mut positive_mismatch, mut negative_mismatch) = (0, 0);
        for (i, (x, y)) in pairs.enumerate() {
            let diff = x ^ y ^ borrow;
            borrow = (!x & y) | (!(x ^ y) & borrow);
            positive_mismatch |= diff ^ ((c >> i) & 1).wrapping_neg();
            negative_mismatch |= diff ^ ((wrapped >> i) & 1).wrapping_neg();
        }
        (positive_mismatch | borrow) & (negative_mismatch | !borrow)
    }

    fn coefficient(&self, u: usize, v: usize, w: usize, c: u64) -> u64 {
        if self.p == 2 {
            1
        } else {
            (c + self.get(v, w) + self.p - self.get(u, w)) % self.p
        }
    }

    /// Largest surviving neighbor, whether it comes first among all common
    /// neighbors, and the triangle coefficient in the order (u,v,w).
    fn triangle(&self, active: &Rows, u: usize, v: usize) -> Option<(usize, bool, u64)> {
        let c = self.get(u, v);
        let mut first = true;
        let a = active.row(u);
        let b = active.row(v);
        for k in (0..a.len()).rev() {
            let common = a[k] & b[k];
            if common == 0 {
                continue;
            }
            let mask = common & self.nonzero(u, v, c, k);
            if mask != 0 {
                let w = 64 * k + 63 - mask.leading_zeros() as usize;
                let coeff = self.coefficient(u, v, w, c);
                return Some((
                    w,
                    first && mask.leading_zeros() == common.leading_zeros(),
                    coeff,
                ));
            }
            first = false;
        }
        None
    }
}

impl<C: Coeffs + Sync, D: Distances + Sync> Engine<'_, C, D> {
    fn planes(&self) -> usize {
        self.ops.coeff_bits().max(1) as usize
    }

    /// Count the bit matrices that fit in the space of the edge order.
    pub(super) fn matrix_slots(&self, edges: usize) -> usize {
        2 * edges / self.matrix_words()
    }

    fn matrix_words(&self) -> usize {
        self.n.saturating_mul(self.n.div_ceil(64)).max(1)
    }

    pub(super) fn sweep_threshold(&self, edges: &[EdgeKey], workers: usize) -> Option<usize> {
        let slots = self.matrix_slots(edges.len());
        let mut matrices = 1 + self.planes();
        if slots < matrices {
            return None;
        }
        if slots / workers > matrices {
            return Some(0);
        }
        if edges
            .chunk_by(EdgeKey::same_diameter)
            .any(|g| self.large_tie(g))
        {
            matrices += 1;
        }
        if slots / workers >= matrices {
            return Some(0);
        }
        // A worker can trade its own triangle heap for the matrices. Each
        // entry holds two words. If one sweep fits, the matrices take
        // at most two words per edge.
        (slots >= matrices).then(|| (matrices * self.matrix_words()).div_ceil(2))
    }

    fn large_tie(&self, group: &[EdgeKey]) -> bool {
        group.len() >= self.n
    }

    pub(super) fn sweep_tail<V: AsRef<[Entry]>>(
        &self,
        edges: &[EdgeKey],
        column: Simplex,
        through: f64,
        work: &mut ColumnScratch,
        owner: impl Fn(u64) -> Option<(u64, Simplex, V)>,
    ) -> Option<Entry> {
        let mut cochain = Cochain {
            planes: (0..self.planes()).map(|_| Rows::new(self.n)).collect(),
            p: self.ops.modulus().into(),
        };
        let add = |x: &mut Cochain, term| {
            let (u, v) = self.bt.unrank_edge(self.ops.index(term), self.n);
            x.add(u, v, self.ops.coeff(term));
        };
        add(
            &mut cochain,
            self.ops.pack(column.diameter, column.index, 1),
        );
        for term in &work.reduction {
            add(&mut cochain, term.entry());
        }
        let resolve = |x: &mut Cochain, pivot: Entry, facet: Facet| {
            if let Some((other, lead, tail)) = owner(self.ops.index(pivot)) {
                for term in self.scaled_reducer(pivot, other, lead, tail.as_ref()) {
                    add(x, term);
                    work.reduction.push(HeapEntry::new(term));
                }
            } else {
                let term = match facet {
                    Facet::Unique(term) => term,
                    Facet::Tied => self.apparent_term(pivot, 1, work),
                };
                let Some(term) = term else { return Some(pivot) };
                add(x, term);
                work.reduction.push(HeapEntry::new(term));
            }
            None
        };
        self.sweep_groups(edges, through, &mut cochain, resolve)
    }

    fn sweep_groups(
        &self,
        edges: &[EdgeKey],
        through: f64,
        x: &mut Cochain,
        mut resolve: impl FnMut(&mut Cochain, Entry, Facet) -> Option<Entry>,
    ) -> Option<Entry> {
        let mut active = Rows::new(self.n);
        for group in edges.chunk_by(EdgeKey::same_diameter) {
            EdgeKey::activate(group, &mut active);
            let diameter = group[0].diameter();
            if diameter <= through {
                continue;
            }
            let pivot = if let [key] = group {
                self.sweep_edge(*key, &active, x, &mut resolve)
            } else if !self.large_tie(group) {
                self.sweep_small_group(group, &active, x, &mut resolve)
            } else {
                let mut tied = Rows::new(self.n);
                EdgeKey::activate(group, &mut tied);
                self.sweep_ties(diameter, &active, &tied, x, |x, p| {
                    resolve(x, p, Facet::Tied)
                })
            };
            if pivot.is_some() {
                return pivot;
            }
        }
        None
    }

    fn sweep_edge(
        &self,
        edge: EdgeKey,
        active: &Rows,
        x: &mut Cochain,
        resolve: &mut impl FnMut(&mut Cochain, Entry, Facet) -> Option<Entry>,
    ) -> Option<Entry> {
        let [u, v] = edge.vertices();
        let diameter = edge.diameter();
        while let Some((w, first, coeff)) = x.triangle(active, u, v) {
            let pivot = self.triangle_entry(diameter, u, v, w, coeff);
            // The unique maximum edge has sign +1 in (u,v,w) order.
            let facet = (first && self.params.use_apparent_pairs)
                .then(|| self.ops.pack(diameter, edge.index(), self.ops.neg(coeff)));
            if let Some(p) = resolve(x, pivot, Facet::Unique(facet)) {
                return Some(p);
            }
        }
        None
    }

    fn triangle_entry(&self, d: f64, u: usize, v: usize, w: usize, coeff: u64) -> Entry {
        let signed = self.ops.mul_sign(usize::from(u < w && w < v), coeff);
        self.ops.pack(d, self.triangle_index(u, v, w), signed)
    }

    /// Each maximum edge yields its highest surviving triangle. A fold can
    /// change any of these candidates, including ones that were zero.
    fn sweep_small_group(
        &self,
        group: &[EdgeKey],
        active: &Rows,
        x: &mut Cochain,
        resolve: &mut impl FnMut(&mut Cochain, Entry, Facet) -> Option<Entry>,
    ) -> Option<Entry> {
        loop {
            let pivot = group
                .iter()
                .filter_map(|&key| {
                    let [u, v] = key.vertices();
                    let (w, _, coeff) = x.triangle(active, u, v)?;
                    Some(self.triangle_entry(key.diameter(), u, v, w, coeff))
                })
                .max_by_key(|&pivot| self.ops.index(pivot))?;
            if let Some(p) = resolve(x, pivot, Facet::Tied) {
                return Some(p);
            }
        }
    }

    /// Large tie groups use descending triples (c,b,a), the order of triangle
    /// indices. Each triangle belongs to the first diameter that contains it.
    fn sweep_ties(
        &self,
        d: f64,
        active: &Rows,
        tied: &Rows,
        x: &mut Cochain,
        mut resolve: impl FnMut(&mut Cochain, Entry) -> Option<Entry>,
    ) -> Option<Entry> {
        for c in (2..self.n).rev() {
            for b in (1..c).rev() {
                if !has_edge(active, b, c) {
                    continue;
                }
                let at_d = has_edge(tied, b, c);
                for word in (0..b.div_ceil(64)).rev() {
                    let mut mask = active.row(b)[word] & active.row(c)[word];
                    if !at_d {
                        mask &= tied.row(b)[word] | tied.row(c)[word];
                    }
                    mask &= u64::MAX >> (64 - (b - word * 64).min(64));
                    // The geometry stays fixed. A fold can expose a lower bit
                    // in this word while every earlier row stays zero.
                    while mask != 0 {
                        let coeff = x.get(b, c);
                        let candidates = mask & x.nonzero(b, c, coeff, word);
                        if candidates == 0 {
                            break;
                        }
                        let bit = 63 - candidates.leading_zeros();
                        let a = word * 64 + bit as usize;
                        let index = self.bt.get(c, 3) + self.bt.get(b, 2) + a as u64;
                        let pivot = self.ops.pack(d, index, x.coefficient(b, c, a, coeff));
                        if let Some(p) = resolve(x, pivot) {
                            return Some(p);
                        }
                        mask &= (1u64 << bit) - 1;
                    }
                }
            }
        }
        None
    }
}

enum Facet {
    Unique(Option<Entry>),
    Tied,
}

fn has_edge(rows: &Rows, u: usize, v: usize) -> bool {
    rows.row(u)[v / 64] & (1 << (v % 64)) != 0
}

pub(super) fn distinct_weights(edges: &[EdgeKey]) -> bool {
    edges
        .windows(2)
        .all(|pair| !pair[0].same_diameter(&pair[1]))
}

#[cfg(test)]
#[path = "tests/sweep.rs"]
mod tests;
