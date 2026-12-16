//! Filter bounded triangle searches with adjacency rows at several cutoffs.

use std::ops::ControlFlow;

use crate::adjacency::Rows;
use crate::distances::{Cofacet, Distances};
use crate::field::Coeffs;
use crate::simplex::Simplex;

use super::{EdgeKey, Engine, use_triangle_rows};

impl<C: Coeffs + Sync, D: Distances + Sync> Engine<'_, C, D> {
    pub(super) fn index_triangles(&mut self, sorted: &[EdgeKey]) {
        if self.max_dim != 1
            || !self.params.use_adjacency_rows
            || !use_triangle_rows(self.n, sorted.len())
        {
            return;
        }
        for divisor in [32, 8, 2] {
            let end = sorted.len() / divisor;
            let mut rows = Rows::new(self.n);
            EdgeKey::activate(&sorted[..end], &mut rows);
            self.triangle_rows.push((sorted[end].diameter(), rows));
        }
    }

    pub(super) fn cofacets<T>(
        &self,
        simplex: Simplex,
        vertices: &[usize],
        dim: usize,
        bound: f64,
        visit: impl FnMut(Cofacet) -> ControlFlow<T>,
    ) -> Option<T> {
        // A row may omit some edges tied at the first excluded diameter.
        if D::DENSE && dim == 1 {
            if let Some((_, rows)) = self.triangle_rows.iter().find(|(end, _)| bound < *end) {
                let edge = [vertices[0], vertices[1]];
                return self.bounded_triangles(simplex, edge, rows, bound, visit);
            }
        }
        self.dist
            .for_each_cofacet_bounded(&self.bt, simplex, vertices, dim, false, bound, visit)
    }

    fn bounded_triangles<T>(
        &self,
        edge: Simplex,
        [u, v]: [usize; 2],
        rows: &Rows,
        bound: f64,
        mut visit: impl FnMut(Cofacet) -> ControlFlow<T>,
    ) -> Option<T> {
        for (i, (&a, &b)) in rows.row(u).iter().zip(rows.row(v)).enumerate().rev() {
            let mut common = a & b;
            while common != 0 {
                let bit = 63 - common.leading_zeros() as usize;
                common ^= 1 << bit;
                let w = i * 64 + bit;
                let d = edge
                    .diameter
                    .max(self.dist.get(u, w))
                    .max(self.dist.get(v, w));
                if d > bound {
                    continue;
                }
                if let ControlFlow::Break(value) = visit(Cofacet {
                    index: self.triangle_index(u, v, w),
                    k: usize::from(w > u) + usize::from(w > v),
                    vertex: w,
                    diameter: d,
                }) {
                    return Some(value);
                }
            }
        }
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::Fp;
    use crate::{DistanceMatrix, RipsParams};

    #[test]
    fn a_tie_at_an_index_boundary_keeps_every_triangle_in_order() {
        let [u, v] = [64, 128];
        // Both endpoints are multiples of 32. Each third vertex has
        // the same distance to both, including vertices across word boundaries.
        let data = (1..259)
            .flat_map(|j| (0..j).map(move |i| ((i + j) % 32) as f64))
            .collect();
        let dist = DistanceMatrix::from_condensed(data).unwrap();
        let params = RipsParams::new(1).with_threshold(31.0).with_modulus(3);
        let make = || Engine::new(&dist, &params, Fp::new(3)).unwrap();
        let plain = make();
        let mut indexed = make();
        indexed.index_triangles(&plain.sorted_edge_keys());
        assert_eq!(indexed.triangle_rows.len(), 3);
        let edge = Simplex {
            index: plain.bt.get(v, 2) + u as u64,
            diameter: 0.0,
        };
        for (cutoff, _) in &indexed.triangle_rows {
            for bound in [cutoff - 0.5, *cutoff] {
                let walk = |engine: &Engine<'_, Fp, DistanceMatrix>| {
                    let mut found = Vec::new();
                    let stop = engine.cofacets(edge, &[u, v], 1, bound, |cf| {
                        found.push((cf.vertex, cf.index, cf.k, cf.diameter.to_bits()));
                        ControlFlow::<()>::Continue(())
                    });
                    assert!(stop.is_none());
                    found
                };
                assert_eq!(walk(&indexed), walk(&plain));
            }
        }
    }
}
