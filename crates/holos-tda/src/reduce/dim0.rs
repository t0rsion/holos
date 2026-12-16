use rayon::prelude::*;

use crate::adjacency::Rows;
use crate::budget::Region;
use crate::distances::Distances;
use crate::field::Coeffs;
use crate::simplex::Simplex;
use crate::union_find::UnionFind;
use crate::{Bar, Diagram};

use super::sweep::distinct_weights;
use super::{Engine, PairScratch, Pairing};

/// The fewest cycle edges that justify allocating activation rows.
const MIN_CYCLE_EDGES: usize = 1024;

// A forest takes at most n - 1 edges. The three triangle bitmaps
// together cost at most 3/8 of the edge order.
pub(crate) fn use_triangle_rows(n: usize, edges: usize) -> bool {
    edges.saturating_sub(n.saturating_sub(1)) >= MIN_CYCLE_EDGES
        && n.saturating_mul(n.div_ceil(64)) <= edges / 4
}

/// At equal diameters, descending (v, u) orders edges by decreasing
/// combinadic rank C(v, 2) + u because 0 <= u < v.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
#[repr(transparent)]
pub(crate) struct EdgeKey(u128);

impl EdgeKey {
    pub(crate) fn new(u: usize, v: usize, diameter: f64) -> Self {
        debug_assert!(u < v && u32::try_from(v).is_ok());
        debug_assert!(diameter.is_finite() && diameter.is_sign_positive());
        let endpoints = ((v as u64) << 32) | u as u64;
        Self((u128::from(diameter.to_bits()) << 64) | u128::from(!endpoints))
    }

    /// Order the finite edges through the cutoff and find the first excluded weight.
    pub(crate) fn through(dist: &impl Distances, cutoff: f64) -> (Vec<Self>, f64) {
        let mut above = f64::INFINITY;
        let mut edges = Vec::new();
        dist.for_each_edge(|v, u, w| {
            if w.is_finite() && w <= cutoff {
                edges.push(EdgeKey::new(u, v, w));
            } else {
                above = above.min(w);
            }
        });
        edges.sort_unstable();
        (edges, above)
    }

    pub(super) fn same_diameter(&self, other: &Self) -> bool {
        self.0 >> 64 == other.0 >> 64
    }

    pub(crate) fn diameter(self) -> f64 {
        f64::from_bits((self.0 >> 64) as u64)
    }

    pub(crate) fn vertices(self) -> [usize; 2] {
        let endpoints = !(self.0 as u64);
        [endpoints as u32 as usize, (endpoints >> 32) as usize]
    }

    pub(crate) fn index(self) -> u64 {
        let [u, v] = self.vertices();
        let v = v as u64;
        v * (v - 1) / 2 + u as u64
    }

    fn simplex(self) -> Simplex {
        Simplex {
            diameter: self.diameter(),
            index: self.index(),
        }
    }

    pub(super) fn closed_rows(n: usize, edges: &[Self]) -> Rows {
        let mut graph = Rows::new(n);
        Self::activate(edges, &mut graph);
        for v in 0..n {
            graph.flip(v, v);
        }
        graph
    }

    pub(super) fn activate(group: &[Self], rows: &mut Rows) {
        for key in group {
            let [u, v] = key.vertices();
            rows.set(u, v);
        }
    }
}

impl<'a, C: Coeffs + Sync, D: Distances + Sync> Engine<'a, C, D> {
    /// Emit the dim-0 bars with one union-find pass and return the dim-1
    /// columns (cycle edges) and their worker budget. Columns follow
    /// reduction order (diameter descending, index ascending).
    ///
    /// The union-find walk stays serial because its result depends on edge
    /// order. The apparent-pair tests can run on the worker pool.
    pub(super) fn dim0_pairs(
        &mut self,
        diagram: &mut Diagram,
        tree_edges: Option<&mut Vec<u64>>,
        h1_serial: bool,
    ) -> (Vec<Simplex>, usize) {
        let sorted = self.sorted_edge_keys();
        let columns = self.walk_sorted_edges(&sorted, diagram, tree_edges);
        if D::DENSE && !columns.is_empty() {
            self.index_triangles(&sorted);
        }
        let workers = if h1_serial {
            1
        } else {
            self.workers(Region::Reduce, columns.len())
        };
        let slots = self.matrix_slots(sorted.len());
        self.min_sweep_entries = columns
            .last()
            .filter(|edge| {
                2.0 * edge.diameter < self.effective_threshold.min(self.dist.max_distance())
            })
            .and_then(|_| self.sweep_threshold(&sorted, workers));
        // H2 and H3 assemble serially with at most two matrices.
        let assemble = matches!(self.max_dim, 2 | 3) && slots >= 2;
        self.edge_order = (self.min_sweep_entries.is_some() || assemble).then_some(sorted);
        (columns, workers)
    }

    fn walk_sorted_edges(
        &self,
        sorted: &[EdgeKey],
        diagram: &mut Diagram,
        tree_edges: Option<&mut Vec<u64>>,
    ) -> Vec<Simplex> {
        let cycle_bound = sorted.len().saturating_sub(self.n.saturating_sub(1));
        let workers = self.workers(Region::Prefilter, cycle_bound);
        let mut union_find = UnionFind::new(self.n);
        let mut columns = Vec::new();
        let row_words = self.n.saturating_mul(self.n.div_ceil(64));
        if self.max_dim > 0
            && self.params.use_apparent_pairs
            && self.params.use_adjacency_rows
            && cycle_bound >= MIN_CYCLE_EDGES
            && row_words <= sorted.len() * 2
        {
            self.walk_edges_by_rows(sorted, &mut union_find, diagram, &mut columns, tree_edges);
        } else {
            self.walk_edges_by_cofacets(
                sorted,
                workers,
                &mut union_find,
                diagram,
                &mut columns,
                tree_edges,
            );
        }
        self.emit_essential_h0(&mut union_find, diagram);
        columns.reverse();
        columns
    }

    pub(super) fn sorted_edge_keys(&self) -> Vec<EdgeKey> {
        // Sparse matrices bound n by u32::MAX. A dense matrix with a larger
        // vertex label would exceed the maximum length of a Vec<f64>.
        assert!(u32::try_from(self.n.saturating_sub(1)).is_ok());
        let mut sorted = self.edge_data(EdgeKey::new);
        match &self.pool {
            Some(pool) if self.workers(Region::Sort, sorted.len()) > 1 => {
                pool.install(|| sorted.par_sort_unstable())
            }
            _ => sorted.sort_unstable(),
        }
        sorted
    }

    fn walk_edges_by_cofacets(
        &self,
        sorted: &[EdgeKey],
        workers: usize,
        union_find: &mut UnionFind,
        diagram: &mut Diagram,
        columns: &mut Vec<Simplex>,
        tree_edges: Option<&mut Vec<u64>>,
    ) {
        let apparent = self.max_dim > 0 && self.params.use_apparent_pairs;
        let distinct = apparent && distinct_weights(sorted);
        let keep_edge = |pairs: &mut PairScratch, key: EdgeKey| {
            if !apparent {
                return true;
            }
            // With distinct weights, a triangle entering with this edge
            // has no other facet of the same diameter.
            if distinct {
                return self
                    .zero_pivot_cofacet_with(&key.vertices(), key.simplex(), 1)
                    .is_none();
            }
            self.zero_apparent(&key.vertices(), key.simplex(), 1, Pairing::Cofacet, pairs)
                .is_none()
        };
        let defer = apparent && workers > 1;
        let mut cycles = Vec::new();
        let mut pairs = PairScratch::default();
        self.walk_edges(sorted, union_find, diagram, tree_edges, |key| {
            if defer {
                cycles.push(key);
            } else if keep_edge(&mut pairs, key) {
                columns.push(key.simplex());
            }
        });
        if defer {
            let workers = self.workers(Region::Prefilter, cycles.len());
            self.filter_cycle_edges(&cycles, workers, &mut Vec::new(), columns, keep_edge);
        }
    }

    fn walk_edges(
        &self,
        edges: &[EdgeKey],
        union_find: &mut UnionFind,
        diagram: &mut Diagram,
        mut tree_edges: Option<&mut Vec<u64>>,
        mut visit_cycle: impl FnMut(EdgeKey),
    ) {
        for &key in edges {
            let [u, v] = key.vertices();
            let (ru, rv) = (union_find.find(u), union_find.find(v));
            if ru != rv {
                emit_dim0_pair(key, diagram, tree_edges.as_deref_mut());
                union_find.link(ru, rv);
            } else if self.max_dim > 0 {
                visit_cycle(key);
            }
        }
    }

    fn emit_essential_h0(&self, union_find: &mut UnionFind, diagram: &mut Diagram) {
        for vertex in 0..self.n {
            if union_find.find(vertex) == vertex {
                diagram.bars.push(Bar {
                    dim: 0,
                    birth: 0.0,
                    death: f64::INFINITY,
                });
            }
        }
    }

    /// At a distinct diameter the new edge is the only possible
    /// maximum facet. Any common neighbor gives an apparent pair.
    fn walk_edges_by_rows(
        &self,
        sorted: &[EdgeKey],
        union_find: &mut UnionFind,
        diagram: &mut Diagram,
        columns: &mut Vec<Simplex>,
        mut tree_edges: Option<&mut Vec<u64>>,
    ) {
        let mut rows = Rows::new(self.n);
        let mut cycles = Vec::new();
        let mut keep = Vec::new();
        for group in sorted.chunk_by(EdgeKey::same_diameter) {
            // Activate every tied edge before testing the first one.
            EdgeKey::activate(group, &mut rows);
            if let [key] = group {
                let [u, v] = key.vertices();
                // Both edges to a common neighbor precede this edge, so its
                // endpoints already belong to the same component.
                if rows.has_common_neighbor(u, v) {
                    continue;
                }
                self.walk_edges(
                    group,
                    union_find,
                    diagram,
                    tree_edges.as_deref_mut(),
                    |edge| columns.push(edge.simplex()),
                );
                continue;
            }
            cycles.clear();
            self.walk_edges(
                group,
                union_find,
                diagram,
                tree_edges.as_deref_mut(),
                |key| cycles.push(key),
            );
            let workers = self.workers(Region::Prefilter, cycles.len());
            self.filter_cycle_edges(&cycles, workers, &mut keep, columns, |_: &mut (), key| {
                let [u, v] = key.vertices();
                !rows.pairs_edge(self.dist, u, v, key.diameter())
            });
        }
    }

    /// Classify cycles independently and append accepted columns in walk order.
    fn filter_cycle_edges<S: Default>(
        &self,
        cycles: &[EdgeKey],
        workers: usize,
        keep: &mut Vec<u8>,
        columns: &mut Vec<Simplex>,
        keep_edge: impl Fn(&mut S, EdgeKey) -> bool + Sync,
    ) {
        if cycles.is_empty() {
            return;
        }
        if workers <= 1 {
            let mut scratch = S::default();
            columns.extend(
                cycles
                    .iter()
                    .copied()
                    .filter(|&key| keep_edge(&mut scratch, key))
                    .map(EdgeKey::simplex),
            );
            return;
        }
        keep.clear();
        keep.resize(cycles.len(), 0);
        let chunk = (cycles.len() / (workers * 4)).clamp(64, 4096);
        self.install(|| {
            keep.par_chunks_mut(chunk)
                .zip(cycles.par_chunks(chunk))
                .for_each_init(S::default, |scratch, (slots, part)| {
                    for (slot, &key) in slots.iter_mut().zip(part) {
                        *slot = u8::from(keep_edge(scratch, key));
                    }
                });
        });
        columns.extend(
            cycles
                .iter()
                .zip(keep)
                .filter_map(|(&key, keep)| (*keep != 0).then_some(key))
                .map(EdgeKey::simplex),
        );
    }
}

fn emit_dim0_pair(edge: EdgeKey, diagram: &mut Diagram, tree_edges: Option<&mut Vec<u64>>) {
    if let Some(tree_edges) = tree_edges {
        tree_edges.push(edge.index());
    }
    let death = edge.diameter();
    if death > 0.0 {
        diagram.bars.push(Bar {
            dim: 0,
            birth: 0.0,
            death,
        });
    }
}
