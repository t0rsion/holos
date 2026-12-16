use crate::budget::{Region, workers};
use crate::combinadic::BinomialTable;
use crate::distances::Distances;
use crate::field::Coeffs;
use crate::simplex::Simplex;
use crate::{Diagram, Result, RipsParams};

use super::model::Capture;
use super::{Engine, H1Capture, H1Pairs, Pivots, RawH1Class};

impl<'a, C: Coeffs + Sync, D: Distances + Sync> Engine<'a, C, D> {
    pub(crate) fn new(dist: &'a D, params: &'a RipsParams, ops: C) -> Result<Self> {
        let pool = if params.threads > 1 {
            Some(crate::budget::thread_pool(params.threads)?)
        } else {
            None
        };
        let n = dist.len();
        let threshold = params.threshold.unwrap_or_else(|| dist.default_threshold());
        // A complex on n points has no simplex above dimension n-1. The clamp
        // also bounds the binomial table for oversized max_dim requests.
        let max_dim = params.max_dim.min(n.saturating_sub(1));
        let bt = BinomialTable::new(n, max_dim + 2, ops.modulus())?;
        let effective_threshold = if threshold == f64::INFINITY {
            f64::MAX
        } else {
            threshold
        };
        Ok(Self {
            dist,
            bt,
            n,
            effective_threshold,
            max_dim,
            params,
            ops,
            pool,
            triangle_rows: Vec::new(),
            min_sweep_entries: None,
            edge_order: None,
        })
    }

    /// Workers for one parallel region, under the run's thread budget.
    /// One means the serial path.
    pub(crate) fn workers(&self, region: Region, work: usize) -> usize {
        match &self.pool {
            Some(_) => workers(region, work, self.params.threads),
            None => 1,
        }
    }

    /// Run `f` on the run-wide worker pool (or inline when serial).
    pub(crate) fn install<R: Send>(&self, f: impl FnOnce() -> R + Send) -> R {
        match &self.pool {
            Some(pool) => pool.install(f),
            None => f(),
        }
    }

    pub(crate) fn run(mut self, diagram: &mut Diagram, mut capture: H1Capture<'_>) -> H1Pairs {
        let ordinary = capture.classes.is_none() && !capture.keep_pairs;
        let mut simplices = Vec::new();
        let mut h1_pairs = H1Pairs::default();
        let (mut columns, mut workers) = self.dim0_pairs(
            diagram,
            capture.keep_pairs.then_some(&mut h1_pairs.tree_edges),
            !ordinary,
        );
        let mut last_pivots = Pivots::default();
        let mut previous = &last_pivots;

        for dim in 1..=self.max_dim {
            let pivots = self.reduce_for_run(
                &columns,
                dim,
                previous,
                diagram,
                workers,
                capture.classes.take(),
            );
            previous = if dim == 1 && capture.keep_pairs {
                h1_pairs.columns = columns;
                h1_pairs.pivots = pivots;
                &h1_pairs.pivots
            } else {
                drop(columns);
                last_pivots = pivots;
                &last_pivots
            };
            if dim == 1 && ordinary {
                self.limit_higher_dimensions();
                if let Some(h2) = self.try_h2_lift(previous) {
                    diagram.bars.extend(h2.bars);
                    break;
                }
            }
            if dim == self.max_dim {
                break;
            }
            columns = self.next_columns(&mut simplices, dim + 1, previous);
            workers = self.workers(Region::Reduce, columns.len());
        }
        h1_pairs
    }

    pub(super) fn next_columns(
        &mut self,
        seeds: &mut Vec<Simplex>,
        dim: usize,
        pivots: &Pivots,
    ) -> Vec<Simplex> {
        if let Some(edges) = self.edge_order.as_deref().filter(|_| self.max_dim <= 3) {
            let columns = if dim == 2 {
                self.assemble_h2_from_edges(edges, pivots)
            } else {
                self.assemble_h3_from_edges(edges, pivots)
            };
            if dim == self.max_dim {
                self.edge_order = None;
            }
            return columns;
        }
        self.edge_order = None;
        if dim == 2 {
            *seeds = self.edges();
        }
        let (next, columns) = self.assemble(seeds, dim, pivots, dim < self.max_dim);
        *seeds = next;
        columns
    }

    fn reduce_for_run(
        &self,
        columns: &[Simplex],
        dim: usize,
        previous: &Pivots,
        diagram: &mut Diagram,
        workers: usize,
        classes: Option<&mut Vec<RawH1Class>>,
    ) -> Pivots {
        if let Some(classes) = classes {
            return self.reduce_dimension_impl(
                columns,
                dim,
                previous,
                diagram,
                Capture::H1(classes),
            );
        }
        if workers <= 1 {
            return self.reduce_dimension(columns, dim, previous, diagram);
        }
        self.reduce_dimension_parallel(columns, dim, previous, workers, diagram)
    }

    #[inline]
    pub(crate) fn in_complex(&self, diameter: f64) -> bool {
        diameter <= self.effective_threshold
    }

    pub(super) fn edges(&self) -> Vec<Simplex> {
        self.edge_data(|u, v, diameter| Simplex {
            diameter,
            index: self.bt.get(v, 2) + u as u64,
        })
    }

    pub(super) fn edge_data<T>(&self, map: impl Fn(usize, usize, f64) -> T) -> Vec<T> {
        let mut edges = Vec::new();
        self.dist.for_each_edge(|v, u, d| {
            if self.in_complex(d) {
                edges.push(map(u, v, d));
            }
        });
        edges
    }
}
