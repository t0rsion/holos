use crate::collapse::{CollapseCertificate, CollapseStats, CollapsedRips, RemovalStep};
use crate::{DistanceMatrix, SparseDistanceMatrix};

pub(crate) fn triangle_dense() -> DistanceMatrix {
    DistanceMatrix::from_condensed(vec![1.0, 1.0, 1.0]).unwrap()
}

pub(crate) fn triangle_sparse() -> SparseDistanceMatrix {
    SparseDistanceMatrix::from_triplets(3, &[(0, 1, 1.0), (0, 2, 1.0), (1, 2, 1.0)]).unwrap()
}

pub(crate) fn stats_for(input: usize, output: usize) -> CollapseStats {
    CollapseStats {
        input_edges: input,
        output_edges: output,
        removed_edges: input - output,
        epochs: 1,
        edge_tests: 0,
        witness_segments: 0,
        max_common_neighborhood: 0,
    }
}

/// Hand-built result for the unit triangle: edge (0, 1) removed with
/// the single witness segment (1.0, apex 2); the path 0-2, 1-2 remains.
pub(crate) fn triangle_result() -> CollapsedRips {
    CollapsedRips {
        matrix: SparseDistanceMatrix::from_triplets(3, &[(0, 2, 1.0), (1, 2, 1.0)]).unwrap(),
        certificate: CollapseCertificate {
            algorithm_version: 1,
            vertex_count: 3,
            requested_threshold: None,
            terminal_level: 1.0,
            input_edge_count: 3,
            output_edge_count: 2,
            steps: vec![RemovalStep {
                u: 0,
                v: 1,
                value: 1.0,
                pass: 1,
                witnesses: vec![(1.0, 2)],
            }],
        },
        stats: stats_for(3, 2),
    }
}

/// Same removal as [`triangle_result`], but at requested threshold 2.0
/// so the terminal level sits above the only critical value 1.0.
pub(crate) fn triangle_result_threshold_two() -> CollapsedRips {
    let mut result = triangle_result();
    result.certificate.requested_threshold = Some(2.0);
    result.certificate.terminal_level = 2.0;
    result
}

pub(crate) fn k4_dense() -> DistanceMatrix {
    DistanceMatrix::from_condensed(vec![1.0; 6]).unwrap()
}

/// Hand-built result for the unit K4: pass 1 removes (0, 1), (0, 2),
/// and (1, 2) in schedule order; the star at vertex 3 remains.
pub(crate) fn k4_result() -> CollapsedRips {
    CollapsedRips {
        matrix: SparseDistanceMatrix::from_triplets(4, &[(0, 3, 1.0), (1, 3, 1.0), (2, 3, 1.0)])
            .unwrap(),
        certificate: CollapseCertificate {
            algorithm_version: 1,
            vertex_count: 4,
            requested_threshold: None,
            terminal_level: 1.0,
            input_edge_count: 6,
            output_edge_count: 3,
            steps: vec![
                RemovalStep {
                    u: 0,
                    v: 1,
                    value: 1.0,
                    pass: 1,
                    witnesses: vec![(1.0, 2)],
                },
                RemovalStep {
                    u: 0,
                    v: 2,
                    value: 1.0,
                    pass: 1,
                    witnesses: vec![(1.0, 3)],
                },
                RemovalStep {
                    u: 1,
                    v: 2,
                    value: 1.0,
                    pass: 1,
                    witnesses: vec![(1.0, 3)],
                },
            ],
        },
        stats: stats_for(6, 3),
    }
}

/// Result with a two-level candidate set for edge (0, 1): vertex 2
/// enters at 1.0, vertex 3 at 2.0, and f(2, 3) = 2.0 keeps vertex 2
/// dominating through the terminal level 2.0. The single recorded step
/// is valid, but the graph is not a fixed point afterward; use this
/// fixture only for rejections that fire inside step 0.
pub(crate) fn two_level_dense() -> DistanceMatrix {
    DistanceMatrix::from_condensed(vec![1.0, 1.0, 1.0, 2.0, 2.0, 2.0]).unwrap()
}

pub(crate) fn two_level_result() -> CollapsedRips {
    CollapsedRips {
        matrix: SparseDistanceMatrix::from_triplets(
            4,
            &[
                (0, 2, 1.0),
                (0, 3, 2.0),
                (1, 2, 1.0),
                (1, 3, 2.0),
                (2, 3, 2.0),
            ],
        )
        .unwrap(),
        certificate: CollapseCertificate {
            algorithm_version: 1,
            vertex_count: 4,
            requested_threshold: Some(2.0),
            terminal_level: 2.0,
            input_edge_count: 6,
            output_edge_count: 5,
            steps: vec![RemovalStep {
                u: 0,
                v: 1,
                value: 1.0,
                pass: 1,
                witnesses: vec![(1.0, 2)],
            }],
        },
        stats: stats_for(6, 5),
    }
}
