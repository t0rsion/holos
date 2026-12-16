use super::Forest;
use crate::DistanceMatrix;

fn components(n: usize, edges: impl Iterator<Item = (usize, usize)>) -> Vec<usize> {
    let mut labels: Vec<_> = (0..n).collect();
    for (u, v) in edges {
        let (a, b) = (labels[u], labels[v]);
        for label in &mut labels {
            if *label == a || *label == b {
                *label = a.min(b);
            }
        }
    }
    labels
}

fn check_prefix(forest: &Forest, weights: &[f64]) {
    use crate::distances::LowerTriangle;

    let dense = DistanceMatrix::from_condensed(weights.to_vec()).unwrap();
    let n = dense.len();
    assert_eq!(forest.threshold(), dense.enclosing_radius());
    for t in [0.0, 1.0, 2.0] {
        let links = forest
            .links
            .iter()
            .enumerate()
            .filter_map(|(i, &(p, d))| (d <= t).then_some((i, p)));
        let edges = dense.edges_at(t).map(|(u, v, _)| (u, v));
        assert_eq!(
            components(n, links),
            components(n, edges),
            "{weights:?} at {t}"
        );
    }
}

#[test]
fn every_four_vertex_forest_preserves_components_at_each_prefix() {
    let palette = [0.0, 1.0, 2.0, f64::INFINITY];
    for mut code in 0..4usize.pow(6) {
        let weights: Vec<_> = (0..6)
            .map(|_| {
                let d = palette[code % 4];
                code /= 4;
                d
            })
            .collect();
        let mut forest = Forest::new(None);
        let mut clipped = Forest::new(Some(1.0));
        check_prefix(&forest, &[]);
        let mut start = 0;
        for width in 1..4 {
            let end = start + width;
            forest.add(&mut weights[start..end].to_vec());
            clipped.add(&mut weights[start..end].to_vec());
            check_prefix(&forest, &weights[..end]);
            start = end;
        }
        let dense = DistanceMatrix::from_condensed(weights).unwrap();
        let t = 1.0;
        let expected = crate::scalar::h0::prim(4, t, |i, j| dense.get(i, j));
        assert_eq!(forest.diagram(t).bars, expected.bars);
        assert_eq!(clipped.diagram(t).bars, expected.bars);
    }
}
