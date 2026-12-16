use std::collections::HashSet;

use crate::distances::{validate_graph_params, validate_triplet};
use crate::{Bar, Error, Result, RipsParams, SparseDistanceMatrix, rips_persistence_sparse};

/// A persistence interval for small positive times, with its endpoint velocities.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DirectionalBar {
    /// Endpoint limits at time zero. Equal finite endpoints mark an interval
    /// that opens from zero lifetime.
    pub bar: Bar,
    /// Right derivative of the birth scale. H0 births have velocity zero.
    pub birth_velocity: f64,
    /// Right derivative of the death scale, or `None` for an infinite death.
    pub death_velocity: Option<f64>,
}

/// Compute right derivatives of Rips intervals on a sparse graph.
///
/// Each edge `(u, v, weight, velocity)` has weight `weight + t * velocity`
/// at time `t`. The `n` vertices enter at scale zero. Omitted pairs stay
/// absent. The inclusive [threshold](RipsParams::threshold) stays fixed.
/// An infinite death means the class survives through the threshold or,
/// without a threshold, through the entire graph.
///
/// For all sufficiently small positive `t`, adding `t` times each velocity
/// to its finite endpoint gives the diagram at `t`. This identity treats
/// the supplied numbers as exact real values. Lexicographic order on
/// `(weight, velocity)` gives the edge order for small positive times.
/// Each simplex with at least two vertices enters at its largest edge
/// rank, so the solver needs no numerical time step.
///
/// Results sort by dimension, then by `(birth, birth_velocity)`, then by
/// `(death, death_velocity)`. Equal intervals can have different velocities.
/// The rows describe a multiset without identifying individual classes.
/// Dropping rows with equal finite endpoints and sorting the remaining
/// bars by dimension, birth, and death recovers the diagram at time zero.
///
/// # Errors
///
/// Each unordered pair may occur at most once. Its vertices must be
/// distinct and in `0..n`. Weights and velocities must be finite.
/// Weights must be nonnegative. A zero weight cannot decrease.
/// At the threshold, a positive velocity would remove the edge
/// immediately, so the function rejects it. These checks cover all edges.
/// Every integer rank must be exactly representable in `f64`.
/// The usual [sparse solver](rips_persistence_sparse) limits apply.
pub fn rips_directional_sparse(
    n: usize,
    edges: &[(usize, usize, f64, f64)],
    params: &RipsParams,
) -> Result<Vec<DirectionalBar>> {
    let threshold = params.threshold.unwrap_or(f64::INFINITY);
    validate_graph_params(n, threshold)?;
    crate::solver::validate_modulus(params.modulus)?;
    let active = active_edges(n, edges, threshold)?;
    let (graph, labels) = rank_graph(n, active)?;
    // The graph already excludes edges above the threshold in the original units.
    let mut ranked = params.clone();
    ranked.threshold = None;
    let diagram = rips_persistence_sparse(&graph, &ranked)?;
    Ok(diagram
        .bars
        .into_iter()
        .map(|bar| decode(bar, &labels))
        .collect())
}

type Edge = (usize, usize, f64, f64);
type Label = (f64, f64);

fn active_edges(n: usize, edges: &[Edge], threshold: f64) -> Result<Vec<Edge>> {
    let mut seen = HashSet::with_capacity(edges.len());
    let mut active = Vec::new();
    for (i, &(u, v, weight, velocity)) in edges.iter().enumerate() {
        validate_triplet(i, u, v, weight, n)?;
        if !seen.insert((u.min(v), u.max(v))) {
            return Err(Error::InvalidInput(format!("duplicate edge ({u}, {v})")));
        }
        validate_velocity((u, v, weight, velocity), threshold)?;
        if weight <= threshold {
            active.push((u, v, canonical_zero(weight), canonical_zero(velocity)));
        }
    }
    Ok(active)
}

fn validate_velocity((u, v, weight, velocity): Edge, threshold: f64) -> Result<()> {
    if !velocity.is_finite() {
        return Err(Error::InvalidInput(format!(
            "edge ({u}, {v}) needs a finite velocity, got {velocity}"
        )));
    }
    if weight == 0.0 && velocity < 0.0 {
        return Err(Error::InvalidInput(format!(
            "edge ({u}, {v}) has zero weight and negative velocity {velocity}"
        )));
    }
    if weight == threshold && velocity > 0.0 {
        return Err(Error::InvalidInput(format!(
            "edge ({u}, {v}) at threshold {threshold} has positive velocity {velocity}"
        )));
    }
    Ok(())
}

fn canonical_zero(x: f64) -> f64 {
    if x == 0.0 { 0.0 } else { x }
}

fn rank_graph(n: usize, mut edges: Vec<Edge>) -> Result<(SparseDistanceMatrix, Vec<Label>)> {
    edges.sort_unstable_by(|a, b| a.2.total_cmp(&b.2).then_with(|| a.3.total_cmp(&b.3)));
    // Stationary zero edges enter with the vertices. Equal labels share a rank.
    let mut labels = vec![(0.0, 0.0)];
    let mut ranked = Vec::with_capacity(edges.len());
    for (u, v, weight, velocity) in edges {
        let label = (weight, velocity);
        if labels.last() != Some(&label) {
            super::check_rank(labels.len())?;
            labels.push(label);
        }
        ranked.push((u, v, (labels.len() - 1) as f64));
    }
    Ok((SparseDistanceMatrix::from_triplets(n, &ranked)?, labels))
}

fn decode(bar: Bar, labels: &[Label]) -> DirectionalBar {
    let (birth, birth_velocity) = labels[bar.birth as usize];
    let (death, death_velocity) = if bar.is_essential() {
        (f64::INFINITY, None)
    } else {
        let (death, velocity) = labels[bar.death as usize];
        (death, Some(velocity))
    };
    DirectionalBar {
        bar: Bar {
            dim: bar.dim,
            birth,
            death,
        },
        birth_velocity,
        death_velocity,
    }
}
