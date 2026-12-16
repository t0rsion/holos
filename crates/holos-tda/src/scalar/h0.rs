//! H0 depends only on the weights in a minimum spanning forest.
//! At each weight, the number of joins equals the drop in component count.

#[cfg(feature = "cli")]
pub(crate) mod lower;

use crate::union_find::kruskal;
use crate::{Bar, Diagram, DistanceMatrix, Result, RipsParams, SparseDistanceMatrix};

pub(crate) fn validate(n: usize, params: &RipsParams) -> Result<()> {
    crate::solver::validate_params(params)?;
    crate::combinadic::BinomialTable::checked_len(n, 2, params.modulus)?;
    Ok(())
}

pub(crate) fn compact(params: &RipsParams) -> bool {
    params.max_dim == 0 && params.dense_storage != crate::DenseStorage::Square
}

pub(super) fn dense(dist: &DistanceMatrix, params: &RipsParams) -> Result<Diagram> {
    validate(dist.len(), params)?;
    // A finite enclosing radius already connects every vertex. If it is
    // infinite, the default includes all finite edges.
    let threshold = params.threshold.unwrap_or(f64::INFINITY);
    Ok(prim(dist.len(), threshold, |i, j| dist.get(i, j)))
}

fn forest_bar(weight: f64, threshold: f64) -> Option<Bar> {
    // Cutting a forest edge above the threshold adds an essential bar.
    let death = if weight > threshold {
        f64::INFINITY
    } else {
        weight
    };
    (death > 0.0).then(|| bar(death))
}

pub(super) fn prim(
    n: usize,
    threshold: f64,
    mut distance: impl FnMut(usize, usize) -> f64,
) -> Diagram {
    let mut remaining: Vec<_> = (0..n).map(|v| (v, f64::INFINITY)).collect();
    let mut diagram = Diagram {
        bars: Vec::with_capacity(n),
    };
    let mut next = 0;
    while !remaining.is_empty() {
        let (selected, weight) = remaining.swap_remove(next);
        if let Some(bar) = forest_bar(weight, threshold) {
            diagram.bars.push(bar);
        }
        let mut minimum = f64::INFINITY;
        next = 0;
        for (i, (v, key)) in remaining.iter_mut().enumerate() {
            *key = key.min(distance(selected, *v));
            if *key < minimum {
                next = i;
                minimum = *key;
            }
        }
    }
    diagram.canonicalize();
    diagram
}

pub(crate) fn sparse(dist: &SparseDistanceMatrix, params: &RipsParams) -> Result<Diagram> {
    validate(dist.len(), params)?;
    let threshold = params.threshold.unwrap_or(f64::MAX).min(f64::MAX);
    // SparseDistanceMatrix bounds the vertex count by u32::MAX.
    let edges: Vec<_> = dist
        .edges()
        .filter(|&(_, _, weight)| weight <= threshold)
        .map(|(u, v, weight)| (weight, u as u32, v as u32))
        .collect();
    let mut bars = Vec::new();
    kruskal(dist.len(), edges, |weight| bars.push(bar(weight)));
    Ok(Diagram { bars })
}

pub(super) fn bar(death: f64) -> Bar {
    Bar {
        dim: 0,
        birth: 0.0,
        death,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::solver;

    #[cfg(all(feature = "cli", target_pointer_width = "64"))]
    #[test]
    fn counted_points_match_graph_edges_and_deaths() {
        let max = f64::MAX;
        for dimensions in [1, 6, 7, 12, 13] {
            let mut points = vec![0.0; 6 * dimensions];
            let coordinates = [-max, 0.0, -0.0, 1.0, 2.0, max];
            for (row, x) in points.chunks_exact_mut(dimensions).zip(coordinates) {
                row[0] = x;
                if dimensions > 1 {
                    row[1] = if x > 0.0 { 1.0 } else { 0.0 };
                }
            }
            for threshold in [-0.0, 1.0, max, f64::INFINITY] {
                let params = RipsParams::new(0).with_threshold(threshold);
                let graph = crate::PointCloudParams::new(threshold);
                let built = crate::PointCloudGraph::build_flat(&points, dimensions, graph).unwrap();
                let strategy = built.stats().strategy;
                let cloud = crate::distances::FlatPoints::borrow(&points, dimensions).unwrap();
                let plan = super::super::points::PointPlan::select(&cloud, &params, Some(strategy));
                assert_eq!(
                    plan.is_some(),
                    threshold == 0.0 || threshold.is_infinite() || !(7..=12).contains(&dimensions)
                );
                if let Some(plan) = plan {
                    let mut edges = 0;
                    let diagram = plan.solve(threshold, Some(&mut edges));
                    assert_eq!(edges, built.matrix().num_edges());
                    assert_eq!(diagram.bars, sparse(built.matrix(), &params).unwrap().bars);
                }
            }
        }
    }

    fn check(dist: &DistanceMatrix, thresholds: &[Option<f64>]) {
        for &threshold in thresholds {
            let mut params = RipsParams::new(1).with_modulus(3);
            params.threshold = threshold;
            let reference = solver::compute(dist, &params).unwrap();
            params.max_dim = 0;
            let output = dense(dist, &params).unwrap();
            let graph = dist.to_sparse_at(f64::INFINITY).unwrap();
            let graph_output = sparse(&graph, &params).unwrap();
            assert_eq!(output.bars, graph_output.bars);
            let bits = |bar: &Bar| (bar.dim, bar.birth.to_bits(), bar.death.to_bits());
            assert_eq!(
                output.bars.iter().map(bits).collect::<Vec<_>>(),
                reference.in_dim(0).map(bits).collect::<Vec<_>>(),
                "threshold {threshold:?}"
            );
        }
    }

    #[test]
    fn tied_forests_match_the_reducer_at_every_cut() {
        let weights = [0.0, 1.0, 2.0, f64::INFINITY];
        for mut code in 0..4usize.pow(6) {
            let mut entries = Vec::new();
            for _ in 0..6 {
                entries.push(weights[code % 4]);
                code /= 4;
            }
            let dist = DistanceMatrix::from_condensed(entries).unwrap();
            check(&dist, &[None, Some(0.0), Some(1.0), Some(2.0)]);
        }
    }

    #[test]
    fn dense_h0_matches_the_ordered_walk_on_a_disconnected_graph() {
        let absent = f64::INFINITY;
        let dist = DistanceMatrix::from_condensed(vec![
            -0.0,
            2.0,
            2.0,
            2.0,
            2.0,
            4.0,
            absent,
            absent,
            absent,
            absent,
            absent,
            absent,
            absent,
            absent,
            f64::MAX,
        ])
        .unwrap();
        check(
            &dist,
            &[
                None,
                Some(-0.0),
                Some(0.0),
                Some(2.0),
                Some(f64::MAX),
                Some(f64::INFINITY),
            ],
        );
    }

    #[test]
    fn dense_h0_matches_the_ordered_walk_with_an_enclosing_vertex() {
        let absent = f64::INFINITY;
        let dist =
            DistanceMatrix::from_condensed(vec![2.0, 1.0, absent, 2.0, absent, f64::MAX]).unwrap();
        assert_eq!(dist.enclosing_radius(), 2.0);
        check(&dist, &[None, Some(1.0), Some(2.0), Some(f64::INFINITY)]);
    }
}
