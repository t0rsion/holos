use crate::distances::Distances;
use crate::{DistanceMatrix, Result, SparseDistanceMatrix};

use super::bitmap::Bitmap;
use super::domination::{Scratch, mark_dirty, test_edge};
use super::model::{CollapseStats, CollapsedRips, RemovalStep};
use super::preparation::{Prepared, finish, prepare, tombstone};

/// Collapse a dense distance matrix with the serial schedule.
///
/// `threshold` follows the engine's rule: `None` means the enclosing
/// radius. Edges above the resolved threshold are dropped before the
/// collapse.
pub fn collapse_dense(dist: &DistanceMatrix, threshold: Option<f64>) -> Result<CollapsedRips> {
    collapse_serial_in(dist, threshold)
}

/// Collapse a sparse distance matrix with the serial schedule.
///
/// `threshold` follows the engine's rule: `None` keeps every listed edge.
pub fn collapse_sparse(
    dist: &SparseDistanceMatrix,
    threshold: Option<f64>,
) -> Result<CollapsedRips> {
    collapse_serial_in(dist, threshold)
}

/// The serial version 1 collapse for the pipeline.
pub(crate) fn collapse_serial_in<D: Distances>(
    dist: &D,
    threshold: Option<f64>,
) -> Result<CollapsedRips> {
    let graph = prepare(dist, threshold)?;
    let bitmap = Bitmap::new(&graph);
    run(graph, bitmap)
}

struct Retests {
    dirty: Vec<bool>,
    all: bool,
}

fn evaluate(
    graph: &Prepared,
    index: usize,
    bitmap: Option<&mut Bitmap>,
    scratch: &mut Scratch,
    stats: &mut CollapseStats,
    retests: &mut Retests,
) -> Option<Vec<(f64, usize)>> {
    let edge = &graph.edges[index];
    stats.edge_tests += 1;
    if let Some(probe) = bitmap.and_then(|rows| rows.probe(graph, index)) {
        stats.max_common_neighborhood = stats.max_common_neighborhood.max(probe.common);
        let apex = probe.apex?;
        // The bitmap only decides edges above the dirty marking limit.
        retests.all = true;
        return Some(vec![(edge.value, apex)]);
    }

    let witnesses = test_edge(
        &graph.adj,
        edge.u,
        edge.v,
        edge.value,
        graph.run.terminal,
        scratch,
    );
    stats.max_common_neighborhood = stats.max_common_neighborhood.max(scratch.cands.len());
    let witnesses = witnesses?;
    // Mark later edges in this pass even if the next pass will test every edge.
    retests.all |= !mark_dirty(&graph.adj, &mut retests.dirty, edge.u, edge.v, scratch);
    Some(witnesses)
}

pub(super) fn run(mut graph: Prepared, mut bitmap: Option<Bitmap>) -> Result<CollapsedRips> {
    let mut stats = CollapseStats::new(graph.edges.len());
    let mut steps: Vec<RemovalStep> = Vec::new();
    let mut scratch = Scratch::default();
    let mut retests = Retests {
        dirty: vec![false; graph.edges.len()],
        all: true,
    };
    loop {
        stats.epochs += 1;
        if let Some(rows) = &mut bitmap {
            rows.start_pass();
        }
        let test_all = std::mem::take(&mut retests.all);
        let mut removed_any = false;
        for idx in 0..graph.edges.len() {
            if !graph.edges[idx].alive || !(test_all || retests.dirty[idx]) {
                continue;
            }
            if let Some(witnesses) = evaluate(
                &graph,
                idx,
                bitmap.as_mut(),
                &mut scratch,
                &mut stats,
                &mut retests,
            ) {
                let edge = &mut graph.edges[idx];
                let (u, v, value) = (edge.u, edge.v, edge.value);
                edge.alive = false;
                tombstone(&mut graph.adj, u, v);
                if let Some(rows) = &mut bitmap {
                    rows.remove(u, v);
                }
                stats.witness_segments += witnesses.len();
                steps.push(RemovalStep {
                    u,
                    v,
                    value,
                    pass: stats.epochs,
                    witnesses,
                });
                removed_any = true;
            }
            retests.dirty[idx] = false;
        }
        if !removed_any {
            break;
        }
    }

    drop(bitmap);
    drop(graph.adj);
    finish(graph.run, &graph.edges, steps, stats)
}
