use super::forest_deaths;
use crate::{DenseStorage, DistanceMatrix, Engine, RipsParams, rips_persistence};

#[cfg(feature = "cli")]
#[test]
fn point_radius_matches_dense_row_maxima() {
    let max = f64::MAX;
    for points in [
        &[7.5, -2.0, 0.3, 4.1, 1.7, -5.2, 0.0, 0.9, 2.8, 3.2][..],
        &[0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0],
        &[-max, 0.0, max, 0.0, 0.0, 0.0],
        &[-max, 0.0, max, 0.0, 0.0, max],
    ] {
        let dense = DistanceMatrix::from_flat_points(points, 2).unwrap();
        assert_eq!(
            super::point_radius(points, 2).to_bits(),
            dense.enclosing_radius().to_bits()
        );
    }
}

fn check(points: &[f64], dimensions: usize, thresholds: &[f64]) {
    let dense = DistanceMatrix::from_flat_points(points, dimensions).unwrap();
    for &threshold in thresholds {
        let solve = |count: Option<&mut usize>| {
            let mut deaths: Vec<_> =
                forest_deaths(points, dense.len(), dimensions, threshold, count)
                    .into_iter()
                    .map(f64::to_bits)
                    .collect();
            deaths.sort_unstable();
            deaths
        };
        let deaths = solve(None);
        let mut edges = 0;
        assert_eq!(solve(Some(&mut edges)), deaths);
        assert_eq!(edges, dense.count_edges_at(threshold));
        for storage in [DenseStorage::Compact, DenseStorage::Square] {
            let params = RipsParams::new(0)
                .with_threshold(threshold)
                .with_engine(Engine::Dense)
                .with_dense_storage(storage);
            let diagram = rips_persistence(&dense, &params).unwrap();
            let expected: Vec<_> = diagram.bars.iter().map(|bar| bar.death.to_bits()).collect();
            assert_eq!(
                deaths, expected,
                "{storage:?}, threshold {threshold}, dimensions {dimensions}, points {points:?}"
            );
        }
    }
}

#[test]
fn tied_deaths_match_dense_on_every_subset_of_a_grid() {
    let grid = [
        [0.0, -0.0],
        [-0.0, 0.0],
        [1.0, 0.0],
        [0.0, 1.0],
        [1.0, 1.0],
        [3.0, 1.0],
        [4.0, 1.0],
    ];
    let diagonal = std::f64::consts::SQRT_2;
    let thresholds = [
        -0.0,
        f64::from_bits(1.0f64.to_bits() - 1),
        1.0,
        f64::from_bits(diagonal.to_bits() - 1),
        diagonal,
        f64::from_bits(diagonal.to_bits() + 1),
        2.0,
        f64::INFINITY,
    ];
    for mask in 0..1 << grid.len() {
        let mut points = Vec::new();
        for (i, point) in grid.iter().enumerate() {
            if mask & (1 << i) != 0 {
                points.extend_from_slice(point);
            }
        }
        check(&points, 2, &thresholds);
    }
}

#[test]
fn clusters_match_dense_before_and_after_they_join() {
    let mut points: Vec<_> = (0..67)
        .flat_map(|i| [(i % 7) as f64, (i / 7) as f64 * 1e6, (i * 13 % 17) as f64])
        .collect();
    points.extend_from_within(..6);
    check(&points, 3, &[5.0, 20.0, 1e6, f64::INFINITY]);
}

#[test]
fn extreme_distances_match_dense_even_at_infinite_threshold() {
    let tiny = f64::from_bits(1);
    let max = f64::MAX;
    let points = [-max, -1e200, -tiny, 0.0, tiny, 1e-200, max];
    check(&points, 1, &[0.0, tiny, 1e-200, 1e200, max, f64::INFINITY]);

    // Cross-component distances overflow in the subtraction or in the norm.
    let points = [-max, 0.0, -max, 1.0, max, 0.0, max, 1.0, 0.0, max];
    check(&points, 2, &[1.0, max, f64::INFINITY]);
}
