use super::FlatPoints;
use crate::DistanceMatrix;

fn check_prefix(points: &[f64], dimensions: usize) -> f64 {
    let cloud = FlatPoints::borrow(points, dimensions).unwrap();
    let (graph, radius) = cloud.h1_prefix(usize::MAX, usize::MAX).unwrap().unwrap();
    let dense = DistanceMatrix::from_cloud(&cloud, 1).unwrap();
    assert!(radius.is_normal() && radius > 0.0);
    assert_eq!(graph.len(), dense.len());
    assert!(graph.num_edges() < dense.count_edges_at(f64::MAX));
    for (u, v, d) in dense.lower_edges() {
        let expected = if d <= radius { d } else { f64::INFINITY };
        assert_eq!(graph.get(u, v).to_bits(), expected.to_bits(), "{u}, {v}");
        if d > radius && d.is_finite() {
            assert!(
                (0..dense.len()).any(|w| dense.get(u, w) < d && dense.get(v, w) < d),
                "no witness for ({u}, {v}) at {d} beyond radius {radius}"
            );
        }
    }
    radius
}

#[test]
fn distance_and_edge_budgets_can_stop_the_trial() {
    let points: Vec<_> = (0..=16).map(f64::from).collect();
    check_prefix(&points, 1);
    let cloud = FlatPoints::borrow(&points, 1).unwrap();
    assert!(cloud.h1_prefix(0, usize::MAX).unwrap().is_none());
    assert!(cloud.h1_prefix(usize::MAX, 0).unwrap().is_none());
}

#[test]
fn duplicates_cannot_witness_a_gap() {
    let points = [-0.0, 0.0, 1.0, 1.0];
    let cloud = FlatPoints::borrow(&points, 1).unwrap();
    let prefix = cloud.h1_prefix(usize::MAX, usize::MAX).unwrap();
    assert!(prefix.is_none());
}

#[test]
fn subnormal_gaps_use_a_normal_radius() {
    let tiny = f64::from_bits(1);
    let mut points = vec![-tiny, -0.0, 0.0, tiny];
    let step = f64::MIN_POSITIVE / 4.0;
    points.extend((1..=32).map(|i| f64::from(i) * step));
    assert_eq!(check_prefix(&points, 1), f64::MIN_POSITIVE);
}

#[test]
fn finite_edges_at_the_largest_weight_have_strict_witnesses() {
    let step = f64::MAX / 4.0;
    let points: Vec<_> = (-4..=4).map(|i| f64::from(i) * step).collect();
    check_prefix(&points, 1);
    let endpoints = [-f64::MAX, f64::MAX];
    let cloud = FlatPoints::borrow(&endpoints, 1).unwrap();
    assert!(cloud.h1_prefix(usize::MAX, usize::MAX).unwrap().is_none());
}

#[test]
fn grid_with_constant_axes_covers_finite_diagonals() {
    for step in [1.0, f64::MAX / 10.0] {
        let points: Vec<_> = (0..81)
            .flat_map(|i| {
                let mut point = [f64::MAX; 3];
                point[1] = f64::from(i / 9) * step;
                point[2] = f64::from(i % 9) * step;
                point
            })
            .collect();
        check_prefix(&points, 3);
    }
}
