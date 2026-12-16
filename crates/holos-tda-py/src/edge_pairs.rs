//! Packed endpoint values and the input indices used to gather their gradients.

use std::collections::HashMap;

use holos_tda::{DistanceMatrix, EdgeDiagram, Error, RipsParams, SparseDistanceMatrix};
use pyo3::prelude::*;

use crate::batch::{Block, packed_offsets, push_bar, row_buffer, solve_clouds};
use crate::common::{decode_triplets, params, to_err};

type PointPairs = (Vec<u8>, Vec<u8>, Vec<u8>, Vec<u8>);

#[pyfunction]
#[pyo3(signature = (blocks, max_dim, threshold, modulus, threads))]
pub(crate) fn point_pairs(
    py: Python<'_>,
    blocks: Vec<Block>,
    max_dim: usize,
    threshold: Option<f64>,
    modulus: u32,
    threads: usize,
) -> PyResult<PointPairs> {
    py.detach(|| {
        let diagrams = solve_clouds(&blocks, max_dim, threshold, modulus, threads, point_edges)?;
        let (rows, offsets) = packed_offsets(diagrams.iter().map(|d| d.bars.len()))?;
        let mut bars = row_buffer::<[f64; 3]>(rows)?;
        let mut vertices = row_buffer::<[[i64; 2]; 2]>(rows)?;
        let mut radii = row_buffer::<f64>(diagrams.len())?;
        for diagram in diagrams {
            radii.extend_from_slice(&diagram.edge_radius.to_ne_bytes());
            for row in diagram.bars {
                push_bar(&mut bars, row.bar);
                for edge in [row.birth_edge, row.death_edge] {
                    let pair = edge.map_or([-1i64; 2], |e| e.map(|v| v as i64));
                    for v in pair {
                        vertices.extend_from_slice(&v.to_ne_bytes());
                    }
                }
            }
        }
        Ok((bars, offsets, vertices, radii))
    })
}

fn point_edges(points: &[f64], d: usize, params: &RipsParams) -> holos_tda::Result<EdgeDiagram> {
    let dist = DistanceMatrix::from_flat_points(points, d)?;
    // In a matrix, infinity means absence. Every pair of points must be present.
    if (1..dist.len()).any(|v| (0..v).any(|u| !dist.get(u, v).is_finite())) {
        return Err(Error::InvalidDistance(
            "a Euclidean distance overflowed float64".into(),
        ));
    }
    holos_tda::rips_edge_pairs(&dist, params)
}

#[allow(clippy::too_many_arguments)]
#[pyfunction]
#[pyo3(signature = (n, triplets, len, max_dim, threshold, modulus, threads))]
pub(crate) fn sparse_pairs(
    py: Python<'_>,
    n: usize,
    triplets: &[u8],
    len: usize,
    max_dim: usize,
    threshold: Option<f64>,
    modulus: u32,
    threads: usize,
) -> PyResult<(Vec<u8>, Vec<u8>, f64)> {
    let params = params(max_dim, threshold, modulus, threads, "off", false)?;
    py.detach(|| {
        let edges = decode_triplets(triplets, len).map_err(to_err)?;
        let graph = SparseDistanceMatrix::from_triplet_iter(n, edges.clone()).map_err(to_err)?;
        if graph.num_edges() != len {
            return Err(pyo3::exceptions::PyValueError::new_err(
                "duplicate undirected edge in weight vector",
            ));
        }
        let pairs = holos_tda::rips_edge_pairs_sparse(&graph, &params).map_err(to_err)?;
        let indices = source_rows(&pairs, edges)?;
        let mut bars = Vec::with_capacity(pairs.bars.len() * 24);
        let mut positions = Vec::with_capacity(pairs.bars.len() * 16);
        for row in pairs.bars {
            push_bar(&mut bars, row.bar);
            for edge in [row.birth_edge, row.death_edge] {
                let position = edge.map_or(-1, |e| indices[&e]);
                positions.extend_from_slice(&position.to_ne_bytes());
            }
        }
        Ok((bars, positions, pairs.edge_radius))
    })
}

fn source_rows(
    pairs: &EdgeDiagram,
    edges: impl Iterator<Item = (usize, usize, f64)>,
) -> PyResult<HashMap<[usize; 2], i64>> {
    // One edge can supply several endpoints. Index only the edges that occur.
    let mut selected = HashMap::new();
    for row in &pairs.bars {
        for edge in [row.birth_edge, row.death_edge].into_iter().flatten() {
            selected.insert(edge, -1);
        }
    }
    for (i, (u, v, _)) in edges.enumerate() {
        if let Some(index) = selected.get_mut(&[u.min(v), u.max(v)]) {
            *index = i as i64;
        }
    }
    if selected.values().any(|&index| index < 0) {
        return Err(pyo3::exceptions::PyRuntimeError::new_err(
            "an endpoint edge is missing from the input",
        ));
    }
    Ok(selected)
}
