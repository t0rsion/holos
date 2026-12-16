use super::{EdgeKey, Proof, Rows, link_prefix};
use crate::distances::Distances;
use crate::field::Z2;
use crate::reduce::Engine;
use crate::{Diagram, DistanceMatrix, RipsParams, solver};

// The edge (0, 1) has a path as its link. The other component is the
// boundary of a cross-polytope until (6, 7) fills it. The final edge
// connects the components without adding a triangle.
fn sphere(dim: usize, fill: bool) -> DistanceMatrix {
    let n = 6 + 2 * (dim + 1);
    let mut data = vec![f64::INFINITY; n * (n - 1) / 2];
    let mut set = |u: usize, v: usize, d| data[v * (v - 1) / 2 + u] = d;
    for v in 2..6 {
        set(0, v, 1.0);
        set(1, v, 1.0);
        if v > 2 {
            set(v - 1, v, 1.0);
        }
    }
    for v in 6..n {
        for u in 6..v / 2 * 2 {
            set(u, v, 1.0);
        }
    }
    set(0, 1, 2.0);
    set(0, 6, 3.0);
    if fill {
        set(6, 7, 2.0);
    }
    DistanceMatrix::from_condensed(data).unwrap()
}

fn check_diagram(dist: &(impl Distances + Sync), params: &RipsParams, death: f64) {
    let short = solver::compute(dist, params).unwrap();
    let full = solver::compute(
        dist,
        &RipsParams {
            use_adjacency_rows: false,
            ..params.clone()
        },
    )
    .unwrap();
    assert_eq!(short.bars, full.bars);
    let bars = short.in_dim(params.max_dim).map(|b| (b.birth, b.death));
    assert!(bars.eq([(1.0, death)]));
}

#[test]
fn a_tied_death_keeps_the_group_and_an_essential_class_survives_the_cut() {
    for dim in [2, 3] {
        for fill in [false, true] {
            let dense = sphere(dim, fill);
            let sparse = dense.to_sparse_at(3.0).unwrap();
            let params = RipsParams::new(dim).with_threshold(3.0);
            let mut engine = Engine::new(&dense, &params, Z2).unwrap();
            let _ = engine.dim0_pairs(&mut Diagram::default(), None, false);
            engine.limit_higher_dimensions();
            let last = if fill { 2.0 } else { 1.0 };
            assert_eq!(engine.effective_threshold, last);
            assert_eq!(engine.edge_order.unwrap().len(), dense.count_edges_at(last));
            let death = if fill { 2.0 } else { f64::INFINITY };
            for (modulus, threads) in [(2, 1), (3, 1), (2, 2)] {
                for mask in 0..8 {
                    let params = RipsParams {
                        modulus,
                        threads,
                        use_apparent_pairs: mask & 1 != 0,
                        use_clearing: mask & 2 != 0,
                        use_emergent_pairs: mask & 4 != 0,
                        ..params.clone()
                    };
                    check_diagram(&dense, &params, death);
                    check_diagram(&sparse, &params, death);
                }
            }
        }
    }
}

#[test]
fn an_octahedral_link_preserves_h2_but_can_kill_h3() {
    let dense = sphere(3, true);
    let params = RipsParams::new(3).with_threshold(3.0);
    let engine = Engine::new(&dense, &params, Z2).unwrap();
    let edges = engine.sorted_edge_keys();
    assert_eq!(
        link_prefix(dense.len(), &edges, 1),
        dense.count_edges_at(1.0)
    );
    assert_eq!(
        link_prefix(dense.len(), &edges, 2),
        dense.count_edges_at(2.0)
    );
}

#[test]
fn a_disconnected_link_blocks_the_cut_across_a_word_boundary() {
    let mut edges = vec![EdgeKey::new(0, 1, 2.0)];
    for u in [0, 1] {
        for v in [63, 64] {
            edges.push(EdgeKey::new(u, v, 1.0));
        }
    }
    edges.sort_unstable();
    assert_eq!(link_prefix(65, &edges, 1), edges.len());
    edges.push(EdgeKey::new(63, 64, 1.0));
    edges.sort_unstable();
    assert_eq!(link_prefix(65, &edges, 1), edges.len() - 1);
}

#[test]
fn a_parallel_higher_cut_keeps_a_late_h1_birth() {
    let mut data = Vec::new();
    for v in 1..10 {
        for u in 0..v {
            data.push(match (u, v) {
                (0, 1) | (8, 9) => 2.0,
                (0, 8) | (1, 9) | (_, ..=7) => 1.0,
                _ => f64::INFINITY,
            });
        }
    }
    let dist = DistanceMatrix::from_condensed(data).unwrap();
    let params = RipsParams {
        use_apparent_pairs: false,
        use_clearing: false,
        ..RipsParams::new(3).with_threads(2)
    };
    let mut engine = Engine::new(&dist, &params, Z2).unwrap();
    engine.dim0_pairs(&mut Diagram::default(), None, false);
    engine.limit_higher_dimensions();
    assert_eq!(engine.effective_threshold, 1.0);
    let short = solver::compute(&dist, &params).unwrap();
    let bars = short.in_dim(1).map(|b| (b.birth, b.death));
    assert!(bars.eq([(2.0, f64::INFINITY)]));
    let full = RipsParams {
        use_adjacency_rows: false,
        ..params
    };
    assert_eq!(short.bars, solver::compute(&dist, &full).unwrap().bars);
}

#[test]
fn the_full_tie_would_supply_spurious_cone_points() {
    // Replace each octahedron vertex by three true twins. Every final
    // edge has a spare twin, but the group creates an H2 class.
    let mut edges = Vec::new();
    for v in 1..18 {
        for u in 0..v {
            if u / 3 == v / 3 || u / 6 != v / 6 {
                let d = if (u, v) == (0, 1) { 1.0 } else { 2.0 };
                edges.push(EdgeKey::new(u, v, d));
            }
        }
    }
    edges.sort_unstable();
    assert_eq!(link_prefix(18, &edges, 1), edges.len());
}

#[test]
fn a_probe_limit_cannot_certify_a_partial_proof() {
    let mut graph = Rows::new(4);
    for v in 0..4 {
        graph.flip(v, v);
        if v > 0 {
            graph.set(v - 1, v);
        }
    }
    let mut proof = Proof {
        graph: &graph,
        budget: 1,
    };
    assert!(!proof.acyclic_through(&mut [15], &mut [0; 3], 2));
    proof.budget = 32;
    assert!(proof.acyclic_through(&mut [15], &mut [0; 3], 2));
}
