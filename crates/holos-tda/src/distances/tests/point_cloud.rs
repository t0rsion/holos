use super::common::Rng;

use super::super::matrix::DistanceMatrix;
use super::super::point_cloud::{PointCloudGraph, PointCloudParams, PointCloudStrategy};
use super::super::sparse::SparseDistanceMatrix;

fn edge_bits(matrix: &SparseDistanceMatrix) -> Vec<(usize, usize, u64)> {
    matrix
        .edges()
        .map(|(u, v, distance)| (u, v, distance.to_bits()))
        .collect()
}

#[test]
fn parallel_lower_rows_keep_the_serial_distance_bits() {
    let mut rng = Rng::new(0x1f04_cc17);
    let d = 24;
    let mut data: Vec<_> = (0..725 * d).map(|_| rng.below(103) as f64 / 13.0).collect();
    data[..4 * d].fill(-0.0);
    data[d] = f64::from_bits(1);
    data[2 * d] = f64::MAX;
    data[3 * d] = -f64::MAX;
    let cloud = super::super::FlatPoints::borrow(&data, d).unwrap();
    let expected = DistanceMatrix::from_flat_points(&data, d).unwrap();
    for threads in [0, 2, 4] {
        let actual = DistanceMatrix::from_cloud(&cloud, threads).unwrap();
        assert_eq!(actual.len(), expected.len());
        assert_eq!(actual.data.len(), expected.data.len());
        for (got, want) in actual.data.iter().zip(&expected.data) {
            assert_eq!(got.to_bits(), want.to_bits());
        }
    }
}

#[test]
fn a_parallel_point_solve_matches_the_serial_matrix() {
    let mut rng = Rng::new(0xc340_c12a);
    for n in [512, 513, 725] {
        let data: Vec<_> = (0..n * 3).map(|_| rng.below(1024) as f64).collect();
        let dist = DistanceMatrix::from_flat_points(&data, 3).unwrap();
        let params = crate::RipsParams::new(1).with_engine(crate::Engine::Dense);
        let expected = crate::rips_persistence(&dist, &params).unwrap();
        let actual =
            crate::rips_persistence_flat_points(&data, 3, &params.with_threads(4)).unwrap();
        assert_eq!(actual.bars, expected.bars);
    }
}

#[test]
fn threshold_point_kernels_match_the_dense_constructor() {
    let mut rng = Rng::new(0x8d47_2016_7f31);
    for dimensions in [0usize, 1, 2, 3, 7, 13] {
        let mut points = Vec::new();
        for i in 0..47 {
            let point = (0..dimensions)
                .map(|axis| {
                    let raw = (rng.next_u64() >> 11) as f64 / (1u64 << 53) as f64;
                    if i % 11 == 0 {
                        axis as f64 * 0.125
                    } else {
                        raw.mul_add(4.0, -2.0)
                    }
                })
                .collect();
            points.push(point);
        }
        let dense = DistanceMatrix::from_points(&points).unwrap();
        for threshold in [0.0, 0.25, 1.0, 4.0, f64::INFINITY] {
            let expected = edge_bits(&dense.to_sparse_at(threshold).unwrap());
            for strategy in [PointCloudStrategy::KdTree, PointCloudStrategy::Exhaustive] {
                let serial = PointCloudGraph::build(
                    &points,
                    PointCloudParams::new(threshold).with_strategy(strategy),
                )
                .unwrap();
                let parallel = PointCloudGraph::build(
                    &points,
                    PointCloudParams::new(threshold)
                        .with_strategy(strategy)
                        .with_threads(3),
                )
                .unwrap();
                assert_eq!(
                    edge_bits(serial.matrix()),
                    expected,
                    "dimensions {dimensions}, threshold {threshold}, strategy {strategy:?}"
                );
                assert_eq!(edge_bits(parallel.matrix()), expected);
                assert_eq!(serial.stats(), parallel.stats());
            }
        }
    }
}

#[test]
fn threshold_point_constructor_preserves_extreme_distance_bits() {
    let tiny = f64::from_bits(1);
    let points = vec![
        vec![0.0, 0.0],
        vec![-0.0, -0.0],
        vec![tiny, 0.0],
        vec![-tiny, 0.0],
        vec![1e-200, 0.0],
        vec![0.0, 1e200],
        vec![1e308, 0.0],
        vec![-1e308, 0.0],
        vec![f64::MAX, 0.0],
        vec![-f64::MAX, 0.0],
    ];
    let dense = DistanceMatrix::from_points(&points).unwrap();
    let flat = points.concat();
    for i in 0..points.len() {
        let row = DistanceMatrix::euclidean_row(&flat, 2, i).unwrap();
        for (j, value) in row.iter().enumerate() {
            assert_eq!(value.to_bits(), dense.get(i, j).to_bits());
        }
    }
    assert!(DistanceMatrix::euclidean_row(&flat, 2, points.len()).is_err());
    assert!(DistanceMatrix::euclidean_row(&[], 0, 0).is_err());
    for threshold in [0.0, tiny, 1e-200, 1e200, f64::MAX, f64::INFINITY] {
        let expected = edge_bits(&dense.to_sparse_at(threshold).unwrap());
        let params = PointCloudParams::new(threshold);
        let serial = PointCloudGraph::build(&points, params.with_threads(0)).unwrap();
        let parallel = PointCloudGraph::build_flat(&flat, 2, params.with_threads(4)).unwrap();
        assert_eq!(
            edge_bits(serial.matrix()),
            expected,
            "threshold {threshold}"
        );
        assert_eq!(edge_bits(parallel.matrix()), expected);
        assert_eq!(serial.stats(), parallel.stats());
    }
}

#[test]
fn automatic_point_route_is_frozen() {
    let low = vec![vec![0.0; 12], vec![1.0; 12]];
    let high = vec![vec![0.0; 13], vec![1.0; 13]];
    assert_eq!(
        PointCloudGraph::build(&low, PointCloudParams::new(1.0))
            .unwrap()
            .stats()
            .strategy,
        PointCloudStrategy::KdTree
    );
    assert_eq!(
        PointCloudGraph::build(&high, PointCloudParams::new(1.0))
            .unwrap()
            .stats()
            .strategy,
        PointCloudStrategy::Exhaustive
    );
    assert_eq!(
        PointCloudGraph::build(&low, PointCloudParams::new(f64::INFINITY))
            .unwrap()
            .stats()
            .strategy,
        PointCloudStrategy::Exhaustive
    );
}

#[test]
fn overflowing_difference_is_an_absent_edge() {
    let d = DistanceMatrix::from_points(&[vec![1e308], vec![-1e308]]).unwrap();
    assert_eq!(d.get(0, 1), f64::INFINITY);
}

#[test]
fn non_finite_coordinates_are_rejected() {
    assert!(DistanceMatrix::from_points(&[vec![f64::INFINITY], vec![0.0]]).is_err());
    assert!(DistanceMatrix::from_points(&[vec![f64::NAN], vec![0.0]]).is_err());
}

#[test]
fn negative_zero_entries_are_normalized() {
    let d = DistanceMatrix::from_condensed(vec![-0.0]).unwrap();
    assert!(d.get(0, 1).is_sign_positive());
}

#[test]
fn validation_errors_carry_the_condensed_index() {
    let err = DistanceMatrix::from_condensed(vec![1.0, f64::NAN, 1.0]).unwrap_err();
    assert!(err.to_string().contains("index 1"), "{err}");
    let err = DistanceMatrix::from_condensed(vec![1.0, 1.0, -2.0]).unwrap_err();
    assert!(err.to_string().contains("index 2"), "{err}");
}

#[test]
fn empty_condensed_means_one_point() {
    assert_eq!(DistanceMatrix::from_condensed(vec![]).unwrap().len(), 1);
}

#[test]
fn flat_point_constructors_match_row_constructors_and_validate_shape() {
    let rows = vec![
        vec![0.0, 0.0, 0.0],
        vec![1.0, 0.0, 0.0],
        vec![0.0, 2.0, 0.0],
        vec![0.0, 0.0, 3.0],
    ];
    let flat: Vec<f64> = rows.iter().flatten().copied().collect();
    let dense_rows = DistanceMatrix::from_points(&rows).unwrap();
    let dense_flat = DistanceMatrix::from_flat_points(&flat, 3).unwrap();
    for i in 0..4 {
        for j in 0..4 {
            assert_eq!(
                dense_rows.get(i, j).to_bits(),
                dense_flat.get(i, j).to_bits()
            );
        }
    }
    let graph_rows = PointCloudGraph::build(&rows, PointCloudParams::new(2.5)).unwrap();
    let graph_flat = PointCloudGraph::build_flat(&flat, 3, PointCloudParams::new(2.5)).unwrap();
    assert_eq!(
        edge_bits(graph_rows.matrix()),
        edge_bits(graph_flat.matrix())
    );
    assert_eq!(graph_rows.stats(), graph_flat.stats());

    assert_eq!(DistanceMatrix::from_flat_points(&[], 3).unwrap().len(), 0);
    assert!(DistanceMatrix::from_flat_points(&[1.0, 2.0, 3.0], 2).is_err());
    assert!(DistanceMatrix::from_flat_points(&[1.0], 0).is_err());
    assert!(DistanceMatrix::from_flat_points(&[f64::NAN, 0.0], 2).is_err());
    assert!(PointCloudGraph::build_flat(&[1.0, 2.0, 3.0], 2, PointCloudParams::new(1.0)).is_err());
}

#[test]
fn wide_cloud_keeps_the_edge_at_a_rounded_threshold() {
    let mut points = vec![vec![0.0; 13]; 2];
    points[1][..3].fill(1.0);
    let threshold = 3.0f64.sqrt();
    assert!(threshold * threshold < 3.0);
    let graph = PointCloudGraph::build(&points, PointCloudParams::new(threshold)).unwrap();
    assert_eq!(edge_bits(graph.matrix()), [(0, 1, threshold.to_bits())]);
}

#[test]
fn high_dimensional_thresholds_match_the_dense_bits() {
    let tiny = f64::from_bits(1);
    for dimensions in [13, 16, 24, 33, 129] {
        let mut points = vec![vec![0.0; dimensions], vec![-0.0; dimensions]];
        for scale in [
            tiny,
            f64::MIN_POSITIVE.sqrt() / 2.0,
            f64::MIN_POSITIVE.sqrt(),
            1.0,
            f64::MAX.sqrt() / 8.0,
            f64::MAX.sqrt(),
            f64::MAX,
        ] {
            points.push(vec![scale; dimensions]);
            points.push(vec![-scale; dimensions]);
            let mut row = vec![scale / 16.0; dimensions];
            row[dimensions - 1] = scale;
            points.push(row);
        }
        let dense = DistanceMatrix::from_points(&points).unwrap();
        for j in 1..points.len() {
            let d = dense.get(j, 0);
            if d == 0.0 || !d.is_finite() {
                continue;
            }
            for threshold in [
                f64::from_bits(d.to_bits() - 1),
                d,
                f64::from_bits(d.to_bits() + 1),
            ] {
                let graph =
                    PointCloudGraph::build(&points, PointCloudParams::new(threshold)).unwrap();
                assert_eq!(
                    edge_bits(graph.matrix()),
                    edge_bits(&dense.to_sparse_at(threshold).unwrap()),
                    "dimensions {dimensions}, threshold {threshold}"
                );
                assert_eq!(
                    graph.stats().distance_evaluations,
                    (points.len() * (points.len() - 1) / 2) as u64
                );
            }
        }
    }
}
