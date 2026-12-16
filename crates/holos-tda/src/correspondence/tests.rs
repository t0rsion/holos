use super::*;
use crate::{RipsParams, rips_persistence_with_classes_sparse};

fn two_squares() -> SparseDistanceMatrix {
    SparseDistanceMatrix::from_triplets(
        7,
        &[
            (0, 1, 1.0),
            (1, 2, 1.0),
            (2, 3, 1.0),
            (0, 3, 1.0),
            (0, 2, 2.0),
            (1, 3, 2.0),
            (3, 4, 1.0),
            (4, 5, 1.0),
            (5, 6, 1.0),
            (3, 6, 1.0),
            (3, 5, 2.0),
            (4, 6, 2.0),
        ],
    )
    .unwrap()
}

#[test]
fn identity_update_proves_the_full_rank_two_space() {
    let graph = two_squares();
    for modulus in [2, 3, 5] {
        let explained =
            rips_persistence_with_classes_sparse(&graph, &RipsParams::new(1).with_modulus(modulus))
                .unwrap();
        let relation = class_correspondences(
            &graph,
            &explained.spaces,
            &graph,
            &explained.spaces,
            modulus,
        )
        .unwrap();
        assert_eq!(relation.len(), 1);
        assert_eq!(relation[0].old_rank, 2);
        assert_eq!(relation[0].relation_rank, 2);
        assert!(relation[0].is_isomorphism());
    }
}

#[test]
fn correspondence_rejects_a_truncated_basis_under_the_original_space_id() {
    let graph = two_squares();
    let mut spaces = rips_persistence_with_classes_sparse(&graph, &RipsParams::new(1))
        .unwrap()
        .spaces;
    spaces[0].basis.pop();
    spaces[0].critical_pairs.pop();
    assert!(class_correspondences(&graph, &spaces, &graph, &spaces, 2).is_err());
}

#[test]
fn correspondence_checks_class_ids_without_provenance() {
    let graph = two_squares();
    let mut spaces = rips_persistence_with_classes_sparse(&graph, &RipsParams::new(1))
        .unwrap()
        .spaces;
    for class in &mut spaces[0].basis {
        class.provenance = None;
    }
    let relation = class_correspondences(&graph, &spaces, &graph, &spaces, 2).unwrap();
    assert!(relation[0].is_isomorphism());
    spaces[0].basis[1].id = BasisClassId::from_bytes([7; 32]);
    assert!(class_correspondences(&graph, &spaces, &graph, &spaces, 2).is_err());
}

#[test]
fn disjoint_active_subgraphs_do_not_invent_a_relation() {
    let old = two_squares();
    let new = SparseDistanceMatrix::from_triplets(
        7,
        &[
            (0, 1, 3.0),
            (1, 2, 3.0),
            (2, 3, 3.0),
            (0, 3, 3.0),
            (0, 2, 4.0),
            (1, 3, 4.0),
            (3, 4, 3.0),
            (4, 5, 3.0),
            (5, 6, 3.0),
            (3, 6, 3.0),
            (3, 5, 4.0),
            (4, 6, 4.0),
        ],
    )
    .unwrap();
    let params = RipsParams::new(1);
    let old_result = rips_persistence_with_classes_sparse(&old, &params).unwrap();
    let new_result = rips_persistence_with_classes_sparse(&new, &params).unwrap();
    let relation =
        class_correspondences(&old, &old_result.spaces, &new, &new_result.spaces, 2).unwrap();
    assert!(relation.is_empty());
}

#[test]
fn correspondence_rejects_unsupported_fields_before_reduction() {
    let graph = two_squares();
    let mut spaces = rips_persistence_with_classes_sparse(&graph, &RipsParams::new(1))
        .unwrap()
        .spaces;
    for modulus in [0, 1, 4, 32771] {
        for class in &mut spaces[0].basis {
            class.cocycle.modulus = modulus;
            class.provenance = None;
        }
        assert!(class_correspondences(&graph, &spaces, &graph, &spaces, modulus).is_err());
    }
}

#[test]
fn comparison_cannot_extend_a_cocycle_over_new_edges() {
    // At scale 2 each side of the square belongs to a new triangle.
    let mut sides = Vec::new();
    let mut triangles = Vec::new();
    for i in 0..4 {
        let j = (i + 1) % 4;
        sides.push((i, j, 1.0));
        triangles.extend([(i, 4 + i, 2.0), (j, 4 + i, 2.0)]);
    }
    let square = SparseDistanceMatrix::from_triplets(8, &sides).unwrap();
    sides.extend(triangles);
    let graph = SparseDistanceMatrix::from_triplets(8, &sides).unwrap();
    let early = RipsParams::new(1).with_threshold(1.0);
    let old = rips_persistence_with_classes_sparse(&graph, &early).unwrap();
    let new = rips_persistence_with_classes_sparse(&graph, &RipsParams::new(1)).unwrap();
    let compare =
        |old_graph| class_correspondences(old_graph, &old.spaces, &graph, &new.spaces, 2).unwrap();
    let relation = compare(&graph);
    assert_eq!(relation.len(), 1);
    assert_eq!(relation[0].scale, 1.0);
    assert!(relation[0].is_isomorphism());
    // With no later edge on the old graph the same class remains valid at 2.
    assert_eq!(compare(&square)[0].scale, 2.0);
}

#[test]
fn correspondence_checks_class_labels_and_sources() {
    let graph = two_squares();
    let result = rips_persistence_with_classes_sparse(&graph, &RipsParams::new(1)).unwrap();
    let check = |old: &[PersistentClassSpace]| {
        class_correspondences(&graph, old, &graph, &result.spaces, 2)
    };
    let mut spaces = result.spaces.clone();
    spaces[0].basis.swap(0, 1);
    assert!(check(&spaces).is_err());
    let mut spaces = result.spaces.clone();
    spaces[0].basis[0].cocycle.terms.clear();
    assert!(check(&spaces).is_err());
    let mut spaces = result.spaces.clone();
    spaces[0].critical_pairs.pop();
    assert!(check(&spaces).is_err());
    let changed: Vec<_> = graph
        .edges()
        .map(|(u, v, d)| (u, v, if d == 1.0 { 0.99 } else { d }))
        .collect();
    let other = SparseDistanceMatrix::from_triplets(7, &changed).unwrap();
    assert!(class_correspondences(&other, &result.spaces, &graph, &result.spaces, 2).is_err());
}
