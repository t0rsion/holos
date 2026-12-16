use proptest::prelude::*;

use super::{Distances, Engine, Pivots};
use crate::field::{Fp, Z2};
use crate::{Diagram, DistanceMatrix, RipsParams, SparseDistanceMatrix, rips_persistence_sparse};

fn check_columns(dist: &(impl Distances + Sync)) {
    for mask in 0..8 {
        let params = RipsParams {
            threshold: Some(6.0),
            modulus: 5,
            use_apparent_pairs: mask & 1 != 0,
            use_clearing: mask & 2 != 0,
            use_emergent_pairs: mask & 4 != 0,
            ..RipsParams::new(3)
        };
        let mut engine = Engine::new(dist, &params, Fp::new(5)).unwrap();
        let mut diagram = Diagram::default();
        let edges = engine.edges();
        let (columns, _) = engine.dim0_pairs(&mut diagram, None, false);
        // The reference must assemble both dimensions from cofacets.
        engine.edge_order = None;
        let h1 = engine.reduce_dimension(&columns, 1, &Pivots::default(), &mut diagram);
        let (triangles, columns) = engine.assemble(&edges, 2, &h1, true);
        let h2 = engine.reduce_dimension(&columns, 2, &h1, &mut diagram);
        let (_, expected) = engine.assemble(&triangles, 3, &h2, false);
        let sorted = engine.sorted_edge_keys();
        let actual = engine.assemble_h3_from_edges(&sorted, &h2);
        assert_eq!(actual, expected, "pruning mask {mask}");
    }
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(32))]

    #[test]
    fn tied_columns_match_cofacet_assembly(weights in prop::collection::vec(0u8..8, 45)) {
        let values = weights.into_iter().map(f64::from).collect();
        let dense = DistanceMatrix::from_condensed(values).unwrap();
        check_columns(&dense);
        check_columns(&dense.to_sparse_at(6.0).unwrap());
    }
}

#[test]
fn a_later_tied_edge_prevents_an_apparent_pair_across_words() {
    // Both 63 and 64 extend (0, 62, 65, 66). Vertex 64 needs a later edge.
    let vertices = [65, 66, 0, 62, 63, 64];
    for later in [65, 66, 0, 62] {
        let mut edges = Vec::new();
        for (i, &u) in vertices.iter().enumerate() {
            for &v in &vertices[..i] {
                let tied = (u, v) == (66, 65) || (u, v) == (64, later);
                edges.push((u, v, if tied { 3.0 } else { 1.0 }));
            }
        }
        check_columns(&SparseDistanceMatrix::from_triplets(67, &edges).unwrap());
    }
}

#[test]
fn one_last_edge_can_give_interleaved_tetrahedron_indices() {
    let mut weights = [0.0; 15];
    check_columns(&DistanceMatrix::from_condensed(weights.to_vec()).unwrap());
    weights[0] = 3.0;
    check_columns(&DistanceMatrix::from_condensed(weights.to_vec()).unwrap());
    // Without (x, 5), the only extension of (0, 1, 2, x) is the other
    // vertex in {3, 4}. It pairs the tetrahedron only when it exceeds x.
    for x in [3, 4] {
        let mut missing = weights;
        missing[10 + x] = f64::INFINITY;
        check_columns(&DistanceMatrix::from_condensed(missing.to_vec()).unwrap());
    }
}

#[test]
fn the_cross_polytope_has_an_h3_bar_with_no_h1_columns() {
    // Every edge after the spanning tree closes a triangle. The last edge
    // joins the opposite vertices 6 and 7 and makes the complex a cone.
    let mut edges = Vec::new();
    let mut add = |u, v| edges.push((u, v, (edges.len() + 1) as f64));
    for i in 0..6 {
        add(7, i);
    }
    add(6, 0);
    for i in 0..6 {
        for j in 0..i {
            if i / 2 != j / 2 {
                add(i, j);
            }
        }
    }
    for i in [2, 3, 4, 5, 1, 7] {
        add(6, i);
    }
    let dist = SparseDistanceMatrix::from_triplets(8, &edges).unwrap();
    for (threshold, death) in [(24.0, f64::INFINITY), (25.0, 25.0)] {
        let params = RipsParams::new(3).with_threshold(threshold);
        let mut engine = Engine::new(&dist, &params, Z2).unwrap();
        assert!(
            engine
                .dim0_pairs(&mut Diagram::default(), None, false)
                .0
                .is_empty()
        );
        assert!(engine.edge_order.is_some());
        let diagram = rips_persistence_sparse(&dist, &params).unwrap();
        let h3: Vec<_> = diagram
            .in_dim(3)
            .map(|bar| (bar.birth, bar.death))
            .collect();
        assert_eq!(h3, [(24.0, death)]);
    }
}
