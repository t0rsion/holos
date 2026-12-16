use super::*;
use crate::collapse::collapse_sparse;
use crate::{
    CertificateLimits, DistanceMatrix, PersistentClassArtifact, rips_persistence_with_classes,
};

fn two_squares() -> (CollapsedRips, ExplainedDiagram) {
    let edges = [
        (0, 1, 1.0),
        (1, 2, 1.0),
        (2, 3, 1.0),
        (0, 3, 1.0),
        (4, 5, 1.0),
        (5, 6, 1.0),
        (6, 7, 1.0),
        (4, 7, 1.0),
    ];
    let matrix = SparseDistanceMatrix::from_triplets(8, &edges).unwrap();
    let collapsed = collapse_sparse(&matrix, None).unwrap();
    let explained =
        rips_persistence_with_classes_sparse(&collapsed.matrix, &RipsParams::new(1)).unwrap();
    (collapsed, explained)
}

#[test]
fn lift_rejects_a_changed_space_interval() {
    let (collapsed, mut explained) = two_squares();
    explained.spaces[0].interval.birth = 0.5;
    assert!(lift_h1_classes(&collapsed, explained).is_err());
}

#[test]
fn lift_rejects_a_changed_space_id() {
    let (collapsed, mut explained) = two_squares();
    explained.spaces[0].id = crate::IntervalGroupId::from_bytes([0; 32]);
    assert!(lift_h1_classes(&collapsed, explained).is_err());
}

#[test]
fn lift_rejects_reordered_basis_vectors() {
    let (collapsed, mut explained) = two_squares();
    explained.spaces[0].basis.swap(0, 1);
    assert!(lift_h1_classes(&collapsed, explained).is_err());
}

#[test]
fn lift_requires_provenance_for_every_basis_vector() {
    let (collapsed, mut explained) = two_squares();
    explained.spaces[0].basis[1].provenance = None;
    let error = lift_h1_classes(&collapsed, explained).unwrap_err();
    assert!(error.to_string().contains("no interval-bound provenance"));
}

#[test]
fn lift_rejects_a_changed_diagram_interval() {
    let (collapsed, mut explained) = two_squares();
    let bars = &mut explained.diagram.bars;
    bars.iter_mut().find(|bar| bar.dim == 1).unwrap().birth = 0.5;
    assert!(lift_h1_classes(&collapsed, explained).is_err());
}

#[test]
fn lift_rejects_a_missing_basis_vector() {
    let (collapsed, mut explained) = two_squares();
    explained.spaces[0].basis.pop();
    assert!(lift_h1_classes(&collapsed, explained).is_err());
}

#[test]
fn lift_rejects_a_truncated_space_even_when_bar_and_pair_counts_match() {
    let (collapsed, mut explained) = two_squares();
    let space = &mut explained.spaces[0];
    space.basis.pop();
    space.critical_pairs.pop();
    assert_eq!(explained.diagram.bars.pop(), Some(space.interval));
    assert!(lift_h1_classes(&collapsed, explained).is_err());
}

#[test]
fn lift_rejects_a_missing_critical_pair() {
    let (collapsed, mut explained) = two_squares();
    explained.spaces[0].critical_pairs.pop();
    assert!(lift_h1_classes(&collapsed, explained).is_err());
}

#[test]
fn lift_rejects_malformed_critical_pairs_on_essential_bars() {
    let (collapsed, explained) = two_squares();
    let rejects = |pair: crate::CriticalPair| {
        let mut bad = explained.clone();
        bad.spaces[0].critical_pairs[0] = pair;
        assert!(lift_h1_classes(&collapsed, bad).is_err());
    };
    let pairs = &explained.spaces[0].critical_pairs;
    for vertices in [vec![], vec![1, 0], vec![0, 0], vec![0, 2], vec![0, 8]] {
        let mut pair = pairs[0].clone();
        pair.birth.vertices = vertices;
        rejects(pair);
    }
    let mut pair = pairs[0].clone();
    pair.birth.value = 0.5;
    rejects(pair);
    let mut pair = pairs[0].clone();
    pair.death = Some(pair.birth.clone());
    rejects(pair);
    rejects(pairs[1].clone());
}

#[test]
fn lift_rejects_duplicate_spaces_for_a_repeated_bar() {
    let (collapsed, mut explained) = two_squares();
    let space = explained.spaces[0].clone();
    explained.diagram.bars.extend([space.interval; 2]);
    explained.spaces.push(space);
    assert!(lift_h1_classes(&collapsed, explained).is_err());
}

#[test]
fn lift_rejects_an_empty_space_even_without_h1_bars() {
    let (collapsed, mut explained) = two_squares();
    explained.spaces[0].basis.clear();
    explained.spaces[0].critical_pairs.clear();
    explained.diagram.bars.retain(|bar| bar.dim != 1);
    let error = lift_h1_classes(&collapsed, explained).unwrap_err();
    assert!(error.to_string().contains("class space has no basis"));
}

fn square_with_late_triangle() -> DistanceMatrix {
    let x = f64::INFINITY;
    // The last edge (3, 4) closes a triangle on the square's cocycle edge (2, 3).
    DistanceMatrix::from_condensed(vec![1.0, x, 1.0, 1.0, x, 1.0, x, x, 1.0, 2.0]).unwrap()
}

#[test]
fn public_lift_preserves_the_selected_scale() {
    let matrix = square_with_late_triangle()
        .to_sparse_at(f64::INFINITY)
        .unwrap();
    let collapsed = collapse_sparse(&matrix, None).unwrap();
    let params = RipsParams::new(1).with_modulus(5).with_threshold(1.0);
    let reduced = rips_persistence_with_classes_sparse(&collapsed.matrix, &params).unwrap();
    let lifted = lift_h1_classes(&collapsed, reduced).unwrap();
    let class = lifted.classes().next().unwrap();
    assert_eq!(class.cocycle.scale, 1.0);
    class.validate_provenance(&matrix).unwrap();
}

#[test]
fn computed_collapse_replays_essential_classes_on_the_source() {
    let dense = square_with_late_triangle();
    let source = dense.to_sparse_at(f64::INFINITY).unwrap();
    let limits = CertificateLimits::default();
    for threshold in [None, Some(1.5), Some(3.0)] {
        let mut params = RipsParams::new(1).with_modulus(5);
        params.threshold = threshold;
        let collapsed = params.clone().with_edge_collapse();
        let check = |plain: ExplainedDiagram, lifted: ExplainedDiagram| {
            let class = lifted.classes().next().unwrap();
            assert_eq!(class, plain.classes().next().unwrap(), "{threshold:?}");
            let proof =
                PersistentClassArtifact::build_for_class(&source, &params, class, limits).unwrap();
            assert_eq!(proof.class(), class);
            #[cfg(holos_repository_tests)]
            holos_tda_check::verify_persistent_class(
                &proof.encode(limits).unwrap(),
                holos_tda_check::ProofLimits::default(),
            )
            .unwrap();
        };
        check(
            rips_persistence_with_classes_sparse(&source, &params).unwrap(),
            rips_persistence_with_classes_sparse(&source, &collapsed).unwrap(),
        );
        check(
            rips_persistence_with_classes(&dense, &params).unwrap(),
            rips_persistence_with_classes(&dense, &collapsed).unwrap(),
        );
    }
}
