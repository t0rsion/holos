use crate::adjacency::Rows;
use crate::distances::Distances;
use crate::field::Coeffs;
use crate::simplex::Simplex;

use super::dim0::EdgeKey;
use super::{Engine, Pivots};

impl<C: Coeffs + Sync, D: Distances + Sync> Engine<'_, C, D> {
    pub(super) fn triangle_index(&self, u: usize, v: usize, w: usize) -> u64 {
        let mut triangle = [u, v, w];
        triangle.sort_unstable();
        let [a, b, c] = triangle;
        a as u64 + self.bt.get(b, 2) + self.bt.get(c, 3)
    }

    /// Assemble H2 columns in reverse filtration order.
    pub(super) fn assemble_h2_from_edges(
        &self,
        sorted: &[EdgeKey],
        h1_pivots: &Pivots,
    ) -> Vec<Simplex> {
        self.assemble_from_edges::<2>(sorted, h1_pivots)
    }

    /// Assemble terminal H3 columns without storing the triangles.
    pub(super) fn assemble_h3_from_edges(
        &self,
        sorted: &[EdgeKey],
        h2_pivots: &Pivots,
    ) -> Vec<Simplex> {
        self.assemble_from_edges::<3>(sorted, h2_pivots)
    }

    fn assemble_from_edges<const DIM: usize>(
        &self,
        sorted: &[EdgeKey],
        pivots: &Pivots,
    ) -> Vec<Simplex> {
        let mut prefix = Rows::new(self.n);
        let mut complete = None;
        let mut columns = Vec::new();
        for group in sorted.chunk_by(EdgeKey::same_diameter) {
            let tied = group.len() > 1;
            // A zero pivot can use any edge through this diameter. The two
            // graphs agree at each group boundary, so one copy suffices.
            if tied && self.params.use_apparent_pairs {
                let rows = complete.get_or_insert_with(|| prefix.clone());
                EdgeKey::activate(group, rows);
            }
            let start = columns.len();
            for &key in group {
                let [u, v] = key.vertices();
                prefix.set(u, v);
                let full = match (&mut complete, tied) {
                    (Some(rows), false) => {
                        rows.set(u, v);
                        None
                    }
                    (rows, _) => rows.as_ref(),
                };
                self.append_from_edge::<DIM>(key, &prefix, full, pivots, &mut columns);
            }
            // Only triangles from a single edge already have descending indices.
            if tied || DIM == 3 {
                columns[start..].sort_unstable_by_key(|c| !c.index);
            }
        }
        columns.reverse();
        columns
    }

    /// Each simplex appears when its last edge enters the prefix.
    fn append_from_edge<const DIM: usize>(
        &self,
        edge: EdgeKey,
        prefix: &Rows,
        complete: Option<&Rows>,
        pivots: &Pivots,
        columns: &mut Vec<Simplex>,
    ) {
        let [u, v] = edge.vertices();
        let apparent = self.params.use_apparent_pairs;
        let mut emit = |index| {
            if !self.params.use_clearing || !pivots.contains_key(&index) {
                columns.push(Simplex {
                    diameter: edge.diameter(),
                    index,
                });
            }
        };
        if DIM == 2 {
            extensions([u, v], 0, prefix, complete, apparent, |w| {
                emit(self.triangle_index(u, v, w));
            });
            return;
        }
        // The two vertices outside the last edge have a unique order w < x.
        let u_row = prefix.row(u);
        let v_row = prefix.row(v);
        for (word, (&a, &b)) in u_row.iter().zip(v_row).enumerate() {
            let mut common = a & b;
            while common != 0 {
                let w = 64 * word + common.trailing_zeros() as usize;
                common &= common - 1;
                extensions([u, v, w], w + 1, prefix, complete, apparent, |x| {
                    let mut vertices = [u, v, w, x];
                    vertices.sort_unstable();
                    let [a, b, c, d] = vertices;
                    emit(a as u64 + self.bt.get(b, 2) + self.bt.get(c, 3) + self.bt.get(d, 4));
                });
            }
        }
    }
}

/// The latest equal facet drops the largest vertex outside the last edge.
/// Every extension at or above `first` adds that vertex.
fn extensions<const N: usize>(
    base: [usize; N],
    first: usize,
    prefix: &Rows,
    complete: Option<&Rows>,
    apparent: bool,
    mut emit: impl FnMut(usize),
) {
    let prefix = CommonNeighbors::new(prefix, base);
    let complete = complete.map(|rows| CommonNeighbors::new(rows, base));
    let mut find_largest = apparent;
    let mut paired_row = None;
    for word in (first / 64..prefix.rows[0].len()).rev() {
        let common = prefix.word(word);
        let mut remaining = common;
        if find_largest {
            let all = complete.as_ref().map_or(common, |rows| rows.word(word));
            if all == 0 {
                continue;
            }
            find_largest = false;
            let bit = 63 - all.leading_zeros();
            let mask = 1u64 << bit;
            if common & mask != 0 {
                let z = 64 * word + bit as usize;
                remaining ^= mask;
                paired_row = Some(prefix.graph.row(z));
            }
        }
        // For a smaller extension adjacent to z in the prefix, its first
        // equal cofacet adds z and the latest equal facet drops z.
        remaining &= !paired_row.map_or(0, |row| row[word]);
        if word == first / 64 {
            remaining &= u64::MAX << (first % 64);
        }
        while remaining != 0 {
            let leading = remaining.leading_zeros();
            let bit = 63 - leading;
            let x = 64 * word + bit as usize;
            let larger = common & !(u64::MAX >> leading);
            remaining ^= 1 << bit;
            if !apparent || !prefix.pairs_cofacet(complete.as_ref(), x, word, larger) {
                emit(x);
            }
        }
    }
}

struct CommonNeighbors<'a, const N: usize> {
    graph: &'a Rows,
    rows: [&'a [u64]; N],
}

impl<'a, const N: usize> CommonNeighbors<'a, N> {
    fn new(graph: &'a Rows, base: [usize; N]) -> Self {
        Self {
            graph,
            rows: base.map(|i| graph.row(i)),
        }
    }

    #[inline]
    fn word(&self, k: usize) -> u64 {
        self.rows.iter().fold(u64::MAX, |mask, row| mask & row[k])
    }

    fn pairs_cofacet(&self, complete: Option<&Self>, x: usize, word: usize, larger: u64) -> bool {
        let row = self.graph.row(x);
        if let Some(all) = complete {
            // A later tied edge can change the first equal cofacet. Its
            // added vertex must exceed x and extend the simplex in the prefix.
            let full = all.graph.row(x);
            for k in (word..full.len()).rev() {
                let common = all.word(k) & full[k];
                if common != 0 {
                    let bit = 63 - common.leading_zeros();
                    let y = 64 * k + bit as usize;
                    return y > x && self.word(k) & row[k] & (1 << bit) != 0;
                }
            }
            return false;
        }
        row[word] & larger != 0 || (word + 1..row.len()).any(|k| self.word(k) & row[k] != 0)
    }
}

#[cfg(test)]
#[path = "tests/triangles.rs"]
mod tests;

#[cfg(test)]
#[path = "tests/tetrahedra.rs"]
mod tetrahedra;
