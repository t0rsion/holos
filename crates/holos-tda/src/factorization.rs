//! Vertex-biconnected factorization of sparse flag filtrations.
//!
//! The blocks are computed on the terminal graph. Every clique with at
//! least two vertices lies in one vertex-biconnected block. The
//! positive-dimensional flag chain groups therefore split over those blocks.
//! Finite H0 bars also combine across blocks. Essential H0 bars count
//! components of the whole terminal graph.

mod decomposition;

#[cfg(test)]
mod tests;

use rayon::prelude::*;

use crate::scalar::h0;
use crate::{
    Bar, Diagram, Error, GraphFactorization, Result, RipsParams, SparseDistanceMatrix, solver,
};

use decomposition::{Decomposition, TerminalEdge, block_matrix, decompose};

/// Structural counts for a terminal graph.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct FactorizationSummary {
    /// Vertex-biconnected blocks, including one-edge bridge blocks.
    pub blocks: usize,
    /// Blocks that can contain a graph cycle.
    pub cyclic_blocks: usize,
    /// Edges that are bridges at the terminal level.
    pub bridge_edges: usize,
    /// Edges in all cyclic blocks.
    pub cyclic_edges: usize,
    /// Edges in the largest cyclic block.
    pub largest_cyclic_block_edges: usize,
}

/// Analyze the graph at `threshold` without running persistence.
///
/// `None` includes every listed edge. The same threshold rules apply as in
/// [`crate::rips_persistence_sparse`].
pub fn analyze(
    matrix: &SparseDistanceMatrix,
    threshold: Option<f64>,
) -> Result<FactorizationSummary> {
    let threshold = checked_threshold(threshold)?;
    Ok(decompose(matrix, threshold).summary)
}

pub(crate) fn compute_sparse(
    matrix: &SparseDistanceMatrix,
    params: &RipsParams,
) -> Result<Diagram> {
    if params.max_dim == 0 {
        return h0::sparse(matrix, params);
    }
    if params.factorization == GraphFactorization::Off {
        return solver::compute(matrix, params);
    }
    let threshold = checked_threshold(params.threshold)?;
    let decomposition = decompose(matrix, threshold);
    if !selected(params.factorization, decomposition.summary) {
        return solver::compute(matrix, params);
    }

    h0::validate(matrix.len(), params)?;
    solve_decomposition(decomposition, params)
}

const ESSENTIAL_H0: Bar = Bar {
    dim: 0,
    birth: 0.0,
    death: f64::INFINITY,
};

fn solve_decomposition(decomposition: Decomposition, params: &RipsParams) -> Result<Diagram> {
    let Decomposition {
        edges,
        mut blocks,
        components,
        ..
    } = decomposition;
    let mut diagram = Diagram {
        bars: vec![ESSENTIAL_H0; components],
    };
    // Every cycle lies in one block, so joining the block forests gives a
    // forest. It has the same components as the graph at each cutoff.
    blocks.retain_mut(|block| {
        if block.len() <= 4 {
            emit_small_block(block, &edges, &mut diagram.bars);
            return false;
        }
        block.sort_unstable();
        true
    });
    blocks.sort_unstable();
    solve_blocks(&blocks, &edges, params, &mut diagram.bars)?;
    diagram.canonicalize();
    Ok(diagram)
}

fn emit_small_block(block: &[usize], edges: &[TerminalEdge], bars: &mut Vec<Bar>) {
    // A non-bridge block with at most four edges is a triangle or a square.
    // One heaviest edge closes the cycle. Only the triangle fills at that scale.
    let mut maximum = 0.0;
    for &id in block {
        let mut death = edges[id].value;
        if block.len() > 1 && death > maximum {
            std::mem::swap(&mut death, &mut maximum);
        }
        if death > 0.0 {
            bars.push(Bar {
                death,
                ..ESSENTIAL_H0
            });
        }
    }
    if block.len() == 4 {
        bars.push(Bar {
            dim: 1,
            birth: maximum,
            death: f64::INFINITY,
        });
    }
}

fn solve_blocks(
    blocks: &[Vec<usize>],
    edges: &[TerminalEdge],
    params: &RipsParams,
    bars: &mut Vec<Bar>,
) -> Result<()> {
    if params.threads > 1 && blocks.len() > 1 {
        let pool = crate::budget::thread_pool(params.threads)?;
        let serial = params.clone().with_threads(1);
        let parts = pool.install(|| {
            blocks
                .par_iter()
                .map(|block| solve_block(block, edges, &serial))
                .collect::<Result<Vec<_>>>()
        })?;
        bars.extend(parts.into_iter().flatten());
    } else {
        for block in blocks {
            bars.extend(solve_block(block, edges, params)?);
        }
    }
    Ok(())
}

fn solve_block(block: &[usize], edges: &[TerminalEdge], params: &RipsParams) -> Result<Vec<Bar>> {
    let local = block_matrix(block, edges)?;
    let mut diagram = solver::compute(&local, params)?;
    diagram
        .bars
        .retain(|bar| bar.dim > 0 || !bar.is_essential());
    Ok(diagram.bars)
}

fn checked_threshold(threshold: Option<f64>) -> Result<f64> {
    let threshold = threshold.unwrap_or(f64::INFINITY);
    if threshold.is_nan() || threshold < 0.0 {
        return Err(Error::InvalidInput(format!(
            "threshold must be non-negative, got {threshold}"
        )));
    }
    Ok(if threshold == f64::INFINITY {
        f64::MAX
    } else {
        threshold
    })
}

fn selected(mode: GraphFactorization, summary: FactorizationSummary) -> bool {
    match mode {
        GraphFactorization::Off => false,
        GraphFactorization::Force => true,
        GraphFactorization::Auto => {
            summary.cyclic_blocks >= 2
                && 10u128 * summary.largest_cyclic_block_edges as u128
                    <= 9u128 * summary.cyclic_edges as u128
        }
    }
}
