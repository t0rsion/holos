use std::collections::BinaryHeap;
use std::ops::ControlFlow;

use crate::distances::Distances;
use crate::field::{Coeffs, Entry, HeapEntry};
use crate::simplex::Simplex;

use super::dim0::EdgeKey;
use super::pairing::insert_vertex;
use super::{ColumnScratch, Engine, Pairing};

/// Include every row through one complete diameter level.
#[derive(Clone, Copy)]
pub(super) struct Band {
    pub(super) dim: usize,
    pub(super) through: f64,
}

impl<'a, C: Coeffs + Sync, D: Distances + Sync> Engine<'a, C, D> {
    /// Serial lookups borrow an earlier V-column. Parallel lookups return
    /// a snapshot that remains valid if the owner is displaced.
    pub(crate) fn reduce_column<V: AsRef<[Entry]>>(
        &self,
        column: Simplex,
        dim: usize,
        work: &mut ColumnScratch,
        has_pivot: impl Fn(u64) -> bool,
        owner: impl Fn(u64) -> Option<(u64, Simplex, V)>,
    ) -> Option<Entry> {
        let terminal = self.effective_threshold.min(self.dist.max_distance());
        let full = Band {
            dim,
            through: terminal,
        };
        // Larger rows cannot affect a pivot in the prefix. On exhaustion
        // the current cochain is closed through this diameter.
        let through = match dim {
            1 => 2.0 * column.diameter,
            2 | 3 => column.diameter,
            _ => terminal,
        };
        if through >= terminal {
            return self.reduce_through(column, full, work, has_pivot, owner);
        }
        let prefix = Band { dim, through };
        if let Some(p) = self.reduce_through(column, prefix, work, &has_pivot, &owner) {
            return Some(p);
        }
        let edge = (dim == 1).then_some(column);
        if let Some((lead, edges)) = self.sweep_for(edge, work, 0) {
            return self.sweep_tail(edges, lead, through, work, owner);
        }
        self.rebuild_above(column, through, full, work);
        self.reduce_rows(full, work, owner, edge)
    }

    fn sweep_for(
        &self,
        edge: Option<Simplex>,
        work: &mut ColumnScratch,
        pending: usize,
    ) -> Option<(Simplex, &[EdgeKey])> {
        let edge = edge?;
        let limit = self.min_sweep_entries?;
        if work.reduction.len() < 16 || pending < limit {
            return None;
        }
        let edges = self.edge_order.as_deref()?;
        if limit > 0 {
            work.coboundary = BinaryHeap::new();
        } else {
            work.coboundary.clear();
        }
        Some((edge, edges))
    }

    pub(super) fn reduce_through<V: AsRef<[Entry]>>(
        &self,
        column: Simplex,
        band: Band,
        work: &mut ColumnScratch,
        has_pivot: impl Fn(u64) -> bool,
        owner: impl Fn(u64) -> Option<(u64, Simplex, V)>,
    ) -> Option<Entry> {
        work.reduction.clear();
        if let Some(pivot) = self.init_coboundary(column, band, has_pivot, work) {
            return Some(pivot);
        }
        self.reduce_rows(band, work, owner, None)
    }

    fn reduce_rows<V: AsRef<[Entry]>>(
        &self,
        band: Band,
        work: &mut ColumnScratch,
        owner: impl Fn(u64) -> Option<(u64, Simplex, V)>,
        edge: Option<Simplex>,
    ) -> Option<Entry> {
        let mut p = self.ops.pop_pivot(&mut work.coboundary)?;
        loop {
            if let Some((coeff, lead, terms)) = owner(self.ops.index(p)) {
                self.fold_reducer(p, coeff, lead, terms.as_ref(), band, work);
            } else if !self.reduce_apparent_facet(p, band, work) {
                return Some(p);
            }
            // Canceled rows can hide a complete diameter boundary at the
            // heap top. The next nonzero pivot is still pending.
            let next = self.ops.pop_pivot(&mut work.coboundary)?;
            let ready = edge.filter(|_| next.diameter > p.diameter);
            let pending = work.coboundary.len() + 1;
            if let Some((lead, edges)) = self.sweep_for(ready, work, pending) {
                return self.sweep_tail(edges, lead, p.diameter, work, owner);
            }
            p = next;
        }
    }

    fn rebuild_above(&self, column: Simplex, through: f64, band: Band, work: &mut ColumnScratch) {
        debug_assert!(work.coboundary.is_empty());
        // Index zero comes last at each diameter. The lead stays implicit.
        // `pop_pivot` combines the cofacets of repeated signed terms.
        let last = Simplex {
            index: 0,
            diameter: through,
        };
        let lead = self.ops.pack(column.diameter, column.index, 1);
        let terms = work.reduction.iter().map(|term| term.entry());
        let mut rows = std::mem::take(&mut work.coboundary).into_vec();
        for entry in std::iter::once(lead).chain(terms) {
            self.bt
                .unrank(self.ops.index(entry), band.dim, self.n, &mut work.vertices);
            self.for_each_row_after(entry, &work.vertices, band, last, |row| rows.push(row));
        }
        work.coboundary = BinaryHeap::from(rows);
    }

    pub(crate) fn column_terms<'w>(&self, work: &'w mut ColumnScratch) -> &'w [Entry] {
        work.terms.clear();
        self.drain_into(&mut work.reduction, &mut work.terms);
        &work.terms
    }

    /// The signed facet that cancels an apparent pivot.
    pub(super) fn apparent_term(
        &self,
        p: Entry,
        dim: usize,
        work: &mut ColumnScratch,
    ) -> Option<Entry> {
        if !self.params.use_apparent_pairs {
            return None;
        }
        let simplex = self.ops.simplex(p);
        self.bt
            .unrank(simplex.index, dim + 1, self.n, &mut work.vertices);
        let pair = self.zero_apparent(
            &work.vertices,
            simplex,
            dim + 1,
            Pairing::Facet,
            &mut work.pairs,
        )?;
        let coeff = self.ops.neg(self.ops.mul_sign(pair.k, self.ops.coeff(p)));
        Some(self.ops.pack(pair.other.diameter, pair.other.index, coeff))
    }

    fn reduce_apparent_facet(&self, p: Entry, band: Band, work: &mut ColumnScratch) -> bool {
        let Some(e) = self.apparent_term(p, band.dim, work) else {
            return false;
        };
        work.reduction.push(HeapEntry::new(e));
        self.for_each_row_after(e, &work.pairs.facet, band, self.ops.simplex(p), |row| {
            work.coboundary.push(row)
        });
        true
    }

    /// Return an emergent pivot or build the coboundary through the band.
    /// A worker that loses an emergent claim retries with that pivot occupied.
    pub(super) fn init_coboundary(
        &self,
        column: Simplex,
        band: Band,
        has_pivot: impl Fn(u64) -> bool,
        work: &mut ColumnScratch,
    ) -> Option<Entry> {
        let dim = band.dim;
        let verts = &mut work.vertices;
        let cofacet_verts = &mut work.cofacet_vertices;
        let pairs = &mut work.pairs;
        self.bt.unrank(column.index, dim, self.n, verts);
        let mut heap = std::mem::take(&mut work.coboundary).into_vec();
        heap.clear();
        let mut check_emergent = self.params.use_emergent_pairs;
        let emergent = self.cofacets(column, verts, dim, band.through, |cf| {
            let cofacet = self.ops.pack(cf.diameter, cf.index, self.ops.sign(cf.k));
            heap.push(HeapEntry::new(cofacet));
            if check_emergent && cf.diameter == column.diameter {
                // The map lookup is far cheaper than the apparent-facet
                // test, so gate that test behind the lookup.
                if !has_pivot(cf.index) {
                    let stolen = self.params.use_apparent_pairs && {
                        insert_vertex(cofacet_verts, verts, cf.vertex, cf.k);
                        self.zero_apparent(
                            cofacet_verts,
                            self.ops.simplex(cofacet),
                            dim + 1,
                            Pairing::Facet,
                            pairs,
                        )
                        .is_some()
                    };
                    if !stolen {
                        return ControlFlow::Break(cofacet);
                    }
                }
                check_emergent = false;
            }
            ControlFlow::Continue(())
        });
        if emergent.is_some() {
            heap.clear();
        }
        work.coboundary = BinaryHeap::from(heap);
        emergent
    }

    /// Fold the leading simplex and V-column of the reducer into the working
    /// column. Their combined rows preceding `p` cancel in the field. The
    /// factor cancels row `p` itself, so only later rows need to be added.
    pub(super) fn fold_reducer(
        &self,
        p: Entry,
        other_coeff: u64,
        leading: Simplex,
        v: &[Entry],
        band: Band,
        work: &mut ColumnScratch,
    ) {
        let dim = band.dim;
        let verts = &mut work.vertices;
        let pivot = self.ops.simplex(p);
        for entry in self.scaled_reducer(p, other_coeff, leading, v) {
            self.bt.unrank(self.ops.index(entry), dim, self.n, verts);
            work.reduction.push(HeapEntry::new(entry));
            self.for_each_row_after(entry, verts, band, pivot, |row| work.coboundary.push(row));
        }
    }

    pub(super) fn scaled_reducer<'s>(
        &'s self,
        p: Entry,
        other_coeff: u64,
        leading: Simplex,
        v: &'s [Entry],
    ) -> impl Iterator<Item = Entry> + 's {
        let factor = self.ops.factor(self.ops.coeff(p), other_coeff);
        let lead = self.ops.pack(leading.diameter, leading.index, factor);
        let tail = v.iter().map(move |&term| {
            self.ops.pack(
                term.diameter,
                self.ops.index(term),
                self.ops.mul(self.ops.coeff(term), factor),
            )
        });
        std::iter::once(lead).chain(tail)
    }

    fn for_each_row_after(
        &self,
        entry: Entry,
        verts: &[usize],
        band: Band,
        pivot: Simplex,
        mut push: impl FnMut(HeapEntry),
    ) {
        let ops = &self.ops;
        let entry_coeff = ops.coeff(entry);
        let dim = band.dim;
        self.cofacets(ops.simplex(entry), verts, dim, band.through, |cf| {
            if cf.diameter > pivot.diameter
                || (cf.diameter == pivot.diameter && cf.index < pivot.index)
            {
                let coeff = ops.mul_sign(cf.k, entry_coeff);
                push(HeapEntry::new(ops.pack(cf.diameter, cf.index, coeff)));
            }
            ControlFlow::<()>::Continue(())
        });
    }

    /// Drain the working reduction column, cancelled in the field, into the
    /// V store.
    pub(super) fn drain_into(&self, heap: &mut BinaryHeap<HeapEntry>, out: &mut Vec<Entry>) {
        while let Some(e) = self.ops.pop_pivot(heap) {
            out.push(e);
        }
    }
}
