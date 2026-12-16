use super::{Distances, Engine, center, prefix_length};
use crate::field::Z2;
use crate::{Diagram, DistanceMatrix, RipsParams, solver};

fn matrix(n: usize, mut weight: impl FnMut(usize, usize) -> f64) -> DistanceMatrix {
    let mut data = Vec::new();
    for v in 1..n {
        for u in 0..v {
            data.push(weight(u, v));
        }
    }
    DistanceMatrix::from_condensed(data).unwrap()
}

fn scalar_cutoff(dist: &DistanceMatrix, root: usize, radius: f64) -> f64 {
    let mut order: Vec<_> = (0..dist.len()).filter(|&x| x != root).collect();
    order.sort_by(|&a, &b| dist.get(root, b).total_cmp(&dist.get(root, a)));
    order.push(root);
    let mut cutoff = 0.0f64;
    for (i, &x) in order[..order.len() - 1].iter().enumerate() {
        let later = &order[i + 1..];
        let mut best = f64::INFINITY;
        for &p in later {
            let mut required = dist.get(x, p);
            for &y in later {
                let xy = dist.get(x, y);
                let py = dist.get(p, y);
                if xy <= radius && py > xy {
                    required = required.max(py);
                }
            }
            best = best.min(required);
        }
        cutoff = cutoff.max(best);
    }
    cutoff
}

fn check_cutoff(dist: &DistanceMatrix) {
    let params = RipsParams::new(3).with_threshold(f64::INFINITY);
    let engine = Engine::new(dist, &params, Z2).unwrap();
    let edges = engine.sorted_edge_keys();
    let kept = prefix_length(dist.len(), &edges);
    let radius = dist.enclosing_radius();
    if !radius.is_finite() {
        assert_eq!(kept, None);
        return;
    }
    let (root, actual) = center(dist.len(), &edges).unwrap();
    assert_eq!(actual, radius);
    let cutoff = scalar_cutoff(dist, root, radius);
    assert_eq!(kept.unwrap_or(edges.len()), dist.count_edges_at(cutoff));
}

#[test]
fn all_four_vertex_graphs_match_the_scalar_parent_test() {
    let next = f64::from_bits(1.0f64.to_bits() + 1);
    let weights = [0.0, 1.0, next, f64::INFINITY];
    for mut code in 0..weights.len().pow(6) {
        let dist = matrix(4, |_, _| {
            let d = weights[code % weights.len()];
            code /= weights.len();
            d
        });
        check_cutoff(&dist);
    }
}

#[test]
fn tied_removals_across_words_match_the_scalar_parent_test() {
    for n in [64, 65, 66, 67] {
        check_cutoff(&matrix(n, |u, v| (v - u) as f64));
        check_cutoff(&matrix(n, |u, v| match (u, (7 * u + 3 * v) % 5) {
            (0, _) => 3.0,
            (_, 4) => f64::INFINITY,
            (_, d) => d as f64,
        }));
    }
}

// At 2 the last cross edge closes the sphere. One opposite edge fills
// it at 3. Two leaves delay the first cone point until 4.
fn suspended_square(dim: usize) -> DistanceMatrix {
    let core = 2 * (dim + 1);
    matrix(core + 2, |u, v| {
        if v >= core {
            let leaves = [[1.0, 4.0], [4.0, 1.0]];
            return leaves[v - core].get(u).copied().unwrap_or(5.0);
        }
        match (u, v) {
            (0, 2) => 2.0,
            (0, 1) => 3.0,
            _ if u / 2 != v / 2 => 1.0,
            _ => 5.0,
        }
    })
}

#[test]
fn fallback_preserves_the_edge_order_and_bound() {
    let dist = suspended_square(3);
    for params in [
        RipsParams::new(3).with_threshold(3.5),
        RipsParams::new(4).with_threshold(5.0),
        RipsParams {
            use_adjacency_rows: false,
            ..RipsParams::new(3)
        },
        RipsParams::new(3).with_threshold(0.5),
    ] {
        let mut engine = Engine::new(&dist, &params, Z2).unwrap();
        let _ = engine.dim0_pairs(&mut Diagram::default(), None, false);
        let before = engine.edge_order.clone();
        let through = engine.effective_threshold;
        engine.limit_higher_dimensions();
        assert!(engine.edge_order == before);
        assert_eq!(engine.effective_threshold, through);
    }
}

fn compare_diagrams(dist: &(impl Distances + Sync), params: &RipsParams) {
    let short = solver::compute(dist, params).unwrap();
    let full = solver::compute(
        dist,
        &RipsParams {
            use_adjacency_rows: false,
            ..params.clone()
        },
    )
    .unwrap();
    let bits = |d: &Diagram| {
        d.bars
            .iter()
            .map(|b| (b.dim, b.birth.to_bits(), b.death.to_bits()))
            .collect::<Vec<_>>()
    };
    assert_eq!(bits(&short), bits(&full), "{params:?}");
    let bars = short.in_dim(params.max_dim).map(|b| (b.birth, b.death));
    assert!(bars.eq([(2.0, 3.0)]));
}

#[test]
fn transient_higher_bars_survive_truncation_before_the_radius() {
    for dim in [2, 3] {
        let dense = suspended_square(dim);
        assert_eq!(dense.enclosing_radius(), 4.0);
        let sparse = dense.to_sparse_at(5.0).unwrap();
        let params = RipsParams::new(dim);
        let mut engine = Engine::new(&dense, &params, Z2).unwrap();
        let _ = engine.dim0_pairs(&mut Diagram::default(), None, false);
        engine.limit_higher_dimensions();
        assert_eq!(engine.effective_threshold, 3.0);
        let kept = engine.edge_order.unwrap();
        assert_eq!(kept.len(), dense.count_edges_at(3.0));
        for (modulus, threads) in [(2, 1), (2, 2), (3, 1), (5, 1)] {
            for mask in 0..8 {
                let params = RipsParams {
                    modulus,
                    threads,
                    threshold: Some(f64::INFINITY),
                    use_apparent_pairs: mask & 1 != 0,
                    use_clearing: mask & 2 != 0,
                    use_emergent_pairs: mask & 4 != 0,
                    ..RipsParams::new(dim)
                };
                compare_diagrams(&dense, &params);
                compare_diagrams(&sparse, &params);
            }
        }
    }
}
