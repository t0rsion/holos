use std::collections::BTreeMap;

use super::super::CollapseCertificate;
use super::model::{VerifyError, fail};
use super::replay::replay_serial;
use super::witness::edge_removable;
use crate::SparseDistanceMatrix;

pub(super) fn verify_common(
    n: usize,
    requested: Option<f64>,
    resolved: f64,
    input_edges: &[(usize, usize, f64)],
    matrix: &SparseDistanceMatrix,
    cert: &CollapseCertificate,
) -> Result<(), VerifyError> {
    check_version(cert)?;
    check_header(n, requested, input_edges, matrix, cert)?;
    let terminal = terminal_level(resolved, input_edges);
    if cert.terminal_level().to_bits() != terminal.to_bits() {
        return Err(fail(
            None,
            format!(
                "terminal level mismatch: certificate records {}, input gives {terminal}",
                cert.terminal_level()
            ),
        ));
    }
    let mut adjacency = input_adjacency(n, input_edges);
    replay_serial(&mut adjacency, n, terminal, cert)?;
    check_output(&adjacency, matrix)?;
    check_fixed_point(&adjacency, terminal)
}

fn check_version(cert: &CollapseCertificate) -> Result<(), VerifyError> {
    let version = cert.algorithm_version();
    if version != 1 {
        return Err(fail(
            None,
            format!("unknown algorithm version {version} (expected 1)"),
        ));
    }
    Ok(())
}

fn check_header(
    n: usize,
    requested: Option<f64>,
    input_edges: &[(usize, usize, f64)],
    matrix: &SparseDistanceMatrix,
    cert: &CollapseCertificate,
) -> Result<(), VerifyError> {
    if cert.vertex_count() != n {
        return Err(fail(
            None,
            format!(
                "vertex count mismatch: certificate records {}, input has {n}",
                cert.vertex_count()
            ),
        ));
    }
    if matrix.len() != n {
        return Err(fail(
            None,
            format!("output matrix has {} vertices, input has {n}", matrix.len()),
        ));
    }
    check_requested_threshold(requested, cert)?;
    check_edge_counts(input_edges.len(), matrix.num_edges(), cert)
}

fn check_requested_threshold(
    requested: Option<f64>,
    cert: &CollapseCertificate,
) -> Result<(), VerifyError> {
    let threshold_matches = match (cert.requested_threshold(), requested) {
        (None, None) => true,
        (Some(a), Some(b)) => a.to_bits() == b.to_bits(),
        _ => false,
    };
    if !threshold_matches {
        return Err(fail(
            None,
            format!(
                "requested threshold mismatch: certificate records {:?}, caller passed {requested:?}",
                cert.requested_threshold()
            ),
        ));
    }
    Ok(())
}

fn terminal_level(resolved: f64, input_edges: &[(usize, usize, f64)]) -> f64 {
    if resolved.is_finite() {
        resolved
    } else {
        input_edges
            .iter()
            .map(|&(_, _, distance)| distance)
            .fold(0.0, f64::max)
    }
}

fn check_edge_counts(
    input_edges: usize,
    output_edges: usize,
    cert: &CollapseCertificate,
) -> Result<(), VerifyError> {
    if cert.input_edge_count() != input_edges {
        return Err(fail(
            None,
            format!(
                "input edge count mismatch: certificate records {}, thresholded input has {}",
                cert.input_edge_count(),
                input_edges
            ),
        ));
    }
    if cert.output_edge_count() != output_edges {
        return Err(fail(
            None,
            format!(
                "output edge count mismatch: certificate records {}, output matrix has {}",
                cert.output_edge_count(),
                output_edges
            ),
        ));
    }
    if cert.input_edge_count() != cert.output_edge_count() + cert.steps().len() {
        return Err(fail(
            None,
            format!(
                "edge count invariant violated: input {} != output {} + {} steps",
                cert.input_edge_count(),
                cert.output_edge_count(),
                cert.steps().len()
            ),
        ));
    }
    Ok(())
}

fn input_adjacency(n: usize, input_edges: &[(usize, usize, f64)]) -> Vec<BTreeMap<usize, f64>> {
    let mut adj: Vec<BTreeMap<usize, f64>> = vec![BTreeMap::new(); n];
    for &(u, v, d) in input_edges {
        adj[u].insert(v, d);
        adj[v].insert(u, d);
    }
    adj
}

fn check_output(
    adjacency: &[BTreeMap<usize, f64>],
    matrix: &SparseDistanceMatrix,
) -> Result<(), VerifyError> {
    for (u, v, d) in matrix.edges() {
        let &replay = adjacency[u]
            .get(&v)
            .ok_or_else(|| fail(None, format!("output matrix has extra edge ({u}, {v})")))?;
        if replay.to_bits() != d.to_bits() {
            return Err(fail(
                None,
                format!(
                    "output edge ({u}, {v}) value mismatch: replay keeps {replay}, matrix has {d}"
                ),
            ));
        }
    }
    // Every output edge is present. Replay stores each edge in both rows.
    if adjacency.iter().map(BTreeMap::len).sum::<usize>() == 2 * matrix.num_edges() {
        return Ok(());
    }
    for (u, list) in adjacency.iter().enumerate() {
        for &v in list.keys() {
            if u < v && !matrix.get(u, v).is_finite() {
                return Err(fail(
                    None,
                    format!("output matrix is missing edge ({u}, {v})"),
                ));
            }
        }
    }
    Ok(())
}

fn check_fixed_point(adjacency: &[BTreeMap<usize, f64>], terminal: f64) -> Result<(), VerifyError> {
    for (u, list) in adjacency.iter().enumerate() {
        for (&v, &distance) in list {
            if u < v && edge_removable(adjacency, u, v, distance, terminal) {
                return Err(fail(
                    None,
                    format!("fixed point violated: edge ({u}, {v}) is still removable"),
                ));
            }
        }
    }
    Ok(())
}
