//! Concurrent column reduction (giotto-ph / Morozov-Nigmetov style). Worker
//! threads reduce columns out of order. They compete for pivots through a
//! shared table under column-order priority. A column whose pivot is held by
//! a larger-indexed column takes the pivot. The same worker then reduces
//! the displaced column against the new owner. Each replacement decreases
//! the owner index, so the table converges to the unique reduced pivot set. The barcode is identical to the serial
//! engine at every thread count.
//!
//! Each pivot's V-column lives in its table entry, so a reader observes an
//! owner and its V-column as one consistent snapshot. All coboundary
//! arithmetic reuses the `&self` methods in [`crate::reduce`].

use std::sync::Arc;
use std::sync::atomic::{AtomicUsize, Ordering};

use dashmap::DashMap;
use dashmap::mapref::entry::Entry as MapEntry;
use rustc_hash::FxBuildHasher;

use crate::distances::Distances;
use crate::field::{Coeffs, Entry};
use crate::reduce::{ColumnScratch, Engine, Pivots};
use crate::simplex::Simplex;
use crate::{Bar, Diagram};

/// A reduced column that owns a pivot: the pivot's coefficient and diameter,
/// the owning column, and the column's V-column (the reducers combined into
/// it, its own leading term implicit).
struct Owner {
    coeff: u64,
    diameter: f64,
    col: usize,
    v: Arc<[Entry]>,
}

/// The shared pivot table: pivot index -> owner. `DashMap` shards over an
/// `RwLock` per shard, so the frequent reads (`get`/`contains`) run in
/// parallel and only claims take a write lock.
type Table = DashMap<u64, Owner, FxBuildHasher>;

/// The smaller column index wins. Return the column that still needs work.
fn claim(table: &Table, index: u64, owner: Owner) -> Option<usize> {
    match table.entry(index) {
        MapEntry::Vacant(slot) => {
            slot.insert(owner);
            None
        }
        MapEntry::Occupied(mut slot) if owner.col < slot.get().col => Some(slot.insert(owner).col),
        MapEntry::Occupied(_) => Some(owner.col),
    }
}

/// Workers share the columns and pivot table for one dimension.
struct Ctx<'a> {
    columns: &'a [Simplex],
    dim: usize,
    table: Table,
    /// One shared allocation reused for every empty V-column.
    empty_v: Arc<[Entry]>,
}

impl<C: Coeffs + Sync, D: Distances + Sync> Engine<'_, C, D> {
    /// Reduce on the worker pool and append the bars to `diagram`.
    /// Only a later dimension needs the pivot registry. Runs that capture
    /// H1 pairs reduce the first dimension serially.
    pub(crate) fn reduce_dimension_parallel(
        &self,
        columns: &[Simplex],
        dim: usize,
        prev_pivots: &Pivots,
        budget: usize,
        diagram: &mut Diagram,
    ) -> Pivots {
        if columns.is_empty() {
            return Pivots::default();
        }
        let table = self.converge(columns, dim, budget);
        let mut pivots = (dim < self.max_dim)
            .then(|| Pivots::with_capacity_and_hasher(table.len(), FxBuildHasher));
        let mut owns_pivot = vec![false; columns.len()];
        for (index, owner) in table {
            owns_pivot[owner.col] = true;
            self.emit_pair(columns[owner.col], owner.diameter, dim, diagram);
            if let Some(pivots) = &mut pivots {
                pivots.insert(index, (owner.coeff, owner.col));
            }
        }
        for (col, &owned) in owns_pivot.iter().enumerate() {
            let column = columns[col];
            if !owned && (self.params.use_clearing || !prev_pivots.contains_key(&column.index)) {
                diagram.bars.push(Bar {
                    dim,
                    birth: column.diameter,
                    death: f64::INFINITY,
                });
            }
        }
        pivots.unwrap_or_default()
    }

    /// Run the workers until the table holds the reduced pivot set.
    fn converge(&self, columns: &[Simplex], dim: usize, budget: usize) -> Table {
        debug_assert!(budget > 0);
        let next = AtomicUsize::new(0);
        let ctx = Ctx {
            columns,
            dim,
            table: DashMap::with_capacity_and_hasher(columns.len(), FxBuildHasher),
            empty_v: Arc::from(Vec::new()),
        };

        self.install(|| {
            rayon::broadcast(|worker| {
                if worker.index() < budget {
                    self.worker(&ctx, &next);
                }
            });
        });

        ctx.table
    }

    /// The converged pivot registry, with the pivot diameter the reduced
    /// output drops: (pivot index, coefficient, owner column, diameter
    /// bits), by pivot index. The thread-invariance gate compares this,
    /// which is wider than the diagram.
    #[cfg(test)]
    pub(crate) fn parallel_pivot_registry(
        &self,
        columns: &[Simplex],
        dim: usize,
        budget: usize,
    ) -> Vec<(u64, u64, usize, u64)> {
        let table = self.converge(columns, dim, budget);
        let mut registry: Vec<(u64, u64, usize, u64)> = table
            .iter()
            .map(|r| {
                let owner = r.value();
                (*r.key(), owner.coeff, owner.col, owner.diameter.to_bits())
            })
            .collect();
        registry.sort_unstable();
        registry
    }

    /// A claim leaves at most one column to retry. The worker finishes it
    /// before taking another column. Only the first out-of-range index
    /// per worker increments `next` past the slice.
    #[inline(never)]
    fn worker(&self, ctx: &Ctx, next: &AtomicUsize) {
        let mut scratch = ColumnScratch::default();
        loop {
            let mut col = next.fetch_add(1, Ordering::Relaxed);
            if col >= ctx.columns.len() {
                return;
            }
            while let Some(retry) = self.reduce_pass(ctx, &mut scratch, col) {
                col = retry;
            }
        }
    }

    /// Reduce column `col` once against the current table.
    fn reduce_pass(&self, ctx: &Ctx, scratch: &mut ColumnScratch, col: usize) -> Option<usize> {
        let p = self.reduce_column(
            ctx.columns[col],
            ctx.dim,
            scratch,
            |index| ctx.table.contains_key(&index),
            |index| {
                // Copy the owner under the read guard. A claim can write the same shard.
                let owner = ctx.table.get(&index)?;
                (owner.col < col).then(|| (owner.coeff, ctx.columns[owner.col], owner.v.clone()))
            },
        )?;
        let terms = self.column_terms(scratch);
        let v = if terms.is_empty() {
            ctx.empty_v.clone()
        } else {
            Arc::from(terms)
        };
        let owner = Owner {
            coeff: self.ops.coeff(p),
            diameter: p.diameter,
            col,
            v,
        };
        claim(&ctx.table, self.ops.index(p), owner)
    }
}

#[cfg(test)]
mod tests;
