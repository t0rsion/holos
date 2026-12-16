use proptest::prelude::*;

use super::{Distances, Engine, Pivots};
use crate::field::Fp;
use crate::{Diagram, DistanceMatrix, RipsParams, SparseDistanceMatrix};

fn check_columns(dist: &(impl Distances + Sync)) {
    for mask in 0..8 {
        let params = RipsParams {
            threshold: Some(12.0),
            modulus: 5,
            use_apparent_pairs: mask & 1 != 0,
            use_clearing: mask & 2 != 0,
            use_emergent_pairs: mask & 4 != 0,
            ..RipsParams::new(2)
        };
        let mut engine = Engine::new(dist, &params, Fp::new(5)).unwrap();
        let mut diagram = Diagram::default();
        let edges = engine.edges();
        let (columns, _) = engine.dim0_pairs(&mut diagram, None, false);
        engine.edge_order = None;
        let pivots = engine.reduce_dimension(&columns, 1, &Pivots::default(), &mut diagram);
        let (_, expected) = engine.assemble(&edges, 2, &pivots, false);
        let sorted = engine.sorted_edge_keys();
        let actual = engine.assemble_h2_from_edges(&sorted, &pivots);
        assert_eq!(actual, expected, "pruning mask {mask}");
    }
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(32))]

    #[test]
    fn tied_columns_match_cofacet_assembly(weights in prop::collection::vec(0u8..16, 91)) {
        let values = weights.into_iter().map(f64::from).collect();
        let dense = DistanceMatrix::from_condensed(values).unwrap();
        check_columns(&dense);
        check_columns(&dense.to_sparse_at(12.0).unwrap());
    }
}

#[test]
fn all_edges_tie_at_zero() {
    check_columns(&DistanceMatrix::from_condensed(vec![0.0; 36]).unwrap());
}

#[test]
fn a_masked_smaller_neighbor_cannot_pair_a_larger_triangle() {
    // The mask removes 61 because it shares a tetrahedron with x.
    // Among the common neighbors, only 61 is adjacent to 62.
    for x in [63, 64] {
        let mut edges = vec![(0, 1, 3.0), (61, x, 1.0), (61, 62, 1.0)];
        for w in [61, 62, x] {
            edges.extend([(0, w, 1.0), (1, w, 1.0)]);
        }
        check_columns(&SparseDistanceMatrix::from_triplets(65, &edges).unwrap());
    }
}

#[test]
fn a_later_edge_changes_the_first_equal_cofacet_across_words() {
    // Both 63 and 64 extend (0, 1, 66). Vertex 64 needs a later tied edge.
    // The latest facet at diameter 3 drops 66 from (0, 1, 64, 66).
    // The triangle cannot pair with either tetrahedron.
    for later in [0, 1] {
        let mut edges = vec![
            (0, 66, 3.0),
            (0, 1, 1.0),
            (1, 66, 1.0),
            (0, 63, 1.0),
            (1, 63, 1.0),
            (63, 66, 1.0),
            (64, 66, 2.0),
        ];
        for u in [0, 1] {
            edges.push((u, 64, if u == later { 3.0 } else { 1.0 }));
        }
        check_columns(&SparseDistanceMatrix::from_triplets(67, &edges).unwrap());
    }
}

#[test]
fn terminal_assembly_keeps_the_edge_order_when_every_h1_column_is_apparent() {
    let dist = DistanceMatrix::from_condensed(vec![1.0; 64 * 63 / 2]).unwrap();
    let params = RipsParams::new(2).with_modulus(5);
    let mut engine = Engine::new(&dist, &params, Fp::new(5)).unwrap();
    let (columns, _) = engine.dim0_pairs(&mut Diagram::default(), None, false);
    assert!(columns.is_empty());
    assert!(engine.edge_order.is_some());
    let triangles = engine.next_columns(&mut Vec::new(), 2, &Pivots::default());
    assert!(triangles.is_empty());
}
