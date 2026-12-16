use super::{Diagram, EdgeKey, Engine, Pivots, Z2, lift};
use crate::distances::Distances;
use crate::{DistanceMatrix, RipsParams, solver};

fn edge(a: usize, b: usize, d: f64) -> EdgeKey {
    EdgeKey::new(a.min(b), a.max(b), d)
}

fn suspension(p: usize, q: usize, cycle: [usize; 4]) -> Vec<EdgeKey> {
    let mut edges = Vec::new();
    for (i, &a) in cycle.iter().enumerate() {
        edges.push(edge(p, a, 1.0));
        edges.push(edge(q, a, 1.0));
        edges.push(edge(a, cycle[(i + 1) % 4], 1.0));
    }
    edges.sort_unstable();
    edges
}

#[test]
fn an_odd_cycle_of_constraints_kills_the_octahedral_class() {
    let mut edges = suspension(0, 1, [2, 3, 4, 5]);
    let cut = edges.len();
    edges.push(edge(6, 7, 2.0));
    let x = [[0, 2, 3]];
    assert_eq!(
        lift(8, &edges, cut, x.into_iter(), 128),
        Some(f64::INFINITY)
    );
    edges.push(edge(0, 1, 3.0));
    assert_eq!(lift(8, &edges, cut, x.into_iter(), 128), Some(3.0));
}

#[test]
fn a_later_obstruction_uses_a_new_triangle_across_words() {
    let (p, q, r) = (66, 130, 131);
    let [a, b, c, d] = [64, 0, 63, 65];
    let mut edges = suspension(p, q, [a, b, c, d]);
    // The extra vertex r is a copy of p with the edge ra missing.
    for v in [p, b, c, d] {
        edges.push(edge(r, v, 1.0));
    }
    edges.sort_unstable();
    let cut = edges.len();
    let x = [[a, b, p]];
    edges.push(edge(r, a, 2.0));
    // The first 5,124 words hold masks and offsets. Four three-word rows
    // fit the zero row and the seed, but no extension through ra.
    assert_eq!(lift(132, &edges, cut, x.into_iter(), 5136), None);
    assert_eq!(
        lift(132, &edges, cut, x.into_iter(), 6000),
        Some(f64::INFINITY)
    );
    // The equator is the link of rq. The new labels force odd parity.
    edges.push(edge(r, q, 3.0));
    assert_eq!(lift(132, &edges, cut, x.into_iter(), 6000), Some(3.0));
    // Adding the coboundary of ab leaves the obstruction unchanged.
    let shifted = [[a, b, q]];
    assert_eq!(lift(132, &edges, cut, shifted.into_iter(), 6000), Some(3.0));
}

#[test]
fn exhausting_the_row_budget_does_not_report_a_death() {
    let mut edges = suspension(0, 1, [2, 3, 4, 5]);
    let cut = edges.len();
    edges.push(edge(0, 1, 2.0));
    // The masks and offsets use 23 words. The zero row and three pairs need four more.
    let x = [[0, 2, 3]];
    assert_eq!(lift(6, &edges, cut, x.into_iter(), 26), None);
    assert_eq!(lift(6, &edges, cut, x.into_iter(), 27), Some(2.0));
}

// The poles 0 and 1 suspend a square. Vertex 0 dominates 6
// before the edge 16 fills the sphere. A second component of the link
// would invalidate the lift, so the extra clique meets the sphere only at 0.
fn tied_sphere(copy_at: f64) -> DistanceMatrix {
    let mut data = Vec::new();
    for v in 1..16 {
        for u in 0..v {
            data.push(match (u, v) {
                (2..=3, 4..=5) | (0, 6..) => 1.0,
                (0..=1, 2..=5) => 2.0,
                (2..=5, 6) => copy_at,
                (1, 6) | (7.., _) => 5.0,
                _ => f64::INFINITY,
            });
        }
    }
    DistanceMatrix::from_condensed(data).unwrap()
}

fn check_lift(dist: &(impl Distances + Sync), flags: u8, expected: Option<&[(f64, f64)]>) {
    let params = RipsParams {
        use_apparent_pairs: flags & 1 != 0,
        use_emergent_pairs: flags & 2 != 0,
        use_clearing: flags & 4 != 0,
        ..RipsParams::new(2).with_threshold(5.0)
    };
    let mut engine = Engine::new(dist, &params, Z2).unwrap();
    let mut diagram = Diagram::default();
    let (columns, _) = engine.dim0_pairs(&mut diagram, None, false);
    let pivots = engine.reduce_dimension(&columns, 1, &Pivots::default(), &mut diagram);
    engine.limit_higher_dimensions();
    let trial = engine.try_h2_lift(&pivots);
    if let Some(expected) = expected {
        let mut bars = trial.unwrap().bars;
        bars.sort_by(|a, b| {
            a.birth
                .total_cmp(&b.birth)
                .then(a.death.total_cmp(&b.death))
        });
        assert_eq!(
            bars.iter().map(|b| (b.birth, b.death)).collect::<Vec<_>>(),
            expected
        );
    } else {
        let edges = engine.edge_order.as_ref().unwrap();
        let cut = crate::reduce::links::link_prefix(dist.len(), edges, 0);
        assert!(cut <= edges.len() / 2);
        let prefix = params.clone().with_threshold(edges[cut - 1].diameter());
        let bars = solver::compute(dist, &prefix).unwrap();
        assert_eq!(bars.in_dim(2).filter(|b| b.is_essential()).count(), 3);
        assert!(trial.is_none());
    }
    let actual = solver::compute(dist, &params).unwrap();
    let full = RipsParams {
        use_adjacency_rows: false,
        ..params
    };
    assert_eq!(actual.bars, solver::compute(dist, &full).unwrap().bars);
}

#[test]
fn a_tied_death_uses_the_whole_prefix_cocycle() {
    for level in [2.0, 5.0] {
        let dist = tied_sphere(level);
        for flags in 0..8 {
            check_lift(&dist, flags, Some(&[(2.0, 5.0)]));
        }
    }
}

// The join of {0,6}, {1,5}, and k isolated vertices has H2 rank k - 1.
// The extra vertex 7 cones off two faces. A disjoint clique keeps enough
// edges in the suffix to exercise the lift.
fn joined_parts(arms: &[(usize, f64)], last: f64) -> DistanceMatrix {
    let mut data = vec![f64::INFINITY; 18 * 17 / 2];
    let mut add = |u: usize, v: usize, d| data[u.max(v) * (u.max(v) - 1) / 2 + u.min(v)] = d;
    for u in [0, 6] {
        for v in [1, 5] {
            add(u, v, 1.0);
        }
    }
    for &(v, d) in arms {
        for u in [0, 1, 5, 6] {
            add(u, v, d);
        }
    }
    for v in 0..4 {
        add(v, 7, 3.5);
    }
    for u in 9..18 {
        for v in 9..u {
            add(v, u, 3.75);
        }
    }
    add(2, 3, 4.0);
    add(2, 4, last);
    DistanceMatrix::from_condensed(data).unwrap()
}

#[test]
fn only_the_sum_of_two_cocycles_extends_across_a_merge() {
    // In the first case both cocycles evaluate to one on the sphere
    // through 2 and 3. Adding (2, 3) fills it. The older interval survives.
    for (weights, last, expected) in [
        ([2.0, 3.0, 1.0], 5.0, [(2.0, 5.0), (3.0, 4.0)]),
        (
            [2.0, 3.0, 1.0],
            f64::INFINITY,
            [(2.0, f64::INFINITY), (3.0, 4.0)],
        ),
        ([2.0, 3.0, 1.0], 4.0, [(2.0, 4.0), (3.0, 4.0)]),
        ([1.0, 2.0, 3.0], 5.0, [(2.0, 4.0), (3.0, 5.0)]),
        ([2.0, 2.0, 1.0], 5.0, [(2.0, 4.0), (2.0, 5.0)]),
    ] {
        let [a, b, c] = weights;
        let dense = joined_parts(&[(2, a), (3, b), (4, c)], last);
        let sparse = dense.to_sparse_at(5.0).unwrap();
        for flags in 0..8 {
            check_lift(&dense, flags, Some(&expected));
            check_lift(&sparse, flags, Some(&expected));
        }
    }
}

#[test]
fn three_survivors_fall_back_to_full_reduction() {
    let dense = joined_parts(&[(2, 2.0), (3, 3.0), (4, 1.0), (8, 2.0)], 5.0);
    check_lift(&dense, 7, None);
}

// Closing a path in its join with a square creates H3. The link of the
// closing edge is the square, so the strong cut cannot discard that edge.
#[test]
fn no_h2_class_survives_the_prefix() {
    let mut data = Vec::new();
    for v in 1..18 {
        for u in 0..v {
            data.push(match (u, v) {
                (0, 3) | (8.., _) => 2.0,
                (_, ..=3) if v == u + 1 => 1.0,
                (0..=3, 4..=7) | (4..=5, 6..=7) => 1.0,
                _ => f64::INFINITY,
            });
        }
    }
    let dist = DistanceMatrix::from_condensed(data).unwrap();
    check_lift(&dist, 7, Some(&[]));
}
