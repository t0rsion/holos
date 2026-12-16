use super::*;
use crate::{
    CircularCoordinateParams, CohomologyLimits, RipsParams, SparseDistanceMatrix,
    circular_coordinate_for_class, continue_circular_coordinate,
    rips_persistence_with_classes_sparse,
};
use holos_tda_check::{CircularProofLimits, verify_circular_coordinate};

fn cycle_graph() -> SparseDistanceMatrix {
    SparseDistanceMatrix::from_triplets(
        8,
        &[
            (0, 1, 1.0),
            (1, 2, 1.0),
            (2, 3, 1.0),
            (3, 4, 1.0),
            (4, 5, 1.0),
            (5, 6, 1.0),
            (6, 7, 1.0),
            (0, 7, 1.0),
        ],
    )
    .unwrap()
}

#[test]
fn coordinate_and_identity_continuation_encode() {
    let graph = cycle_graph();
    let explained =
        rips_persistence_with_classes_sparse(&graph, &RipsParams::new(1).with_modulus(47)).unwrap();
    let coordinate = circular_coordinate_for_class(
        &graph,
        explained.classes().next().unwrap(),
        CircularCoordinateParams::default(),
    )
    .unwrap();
    let single = CircularCoordinateArtifact::from_coordinate(&graph, &coordinate).unwrap();
    let single_bytes = single.encode().unwrap();
    assert!(single_bytes.starts_with(MAGIC));
    assert_eq!(single.summary().states, 1);
    let checked =
        verify_circular_coordinate(&single_bytes, CircularProofLimits::default()).unwrap();
    assert_eq!(checked.coordinates, 1);
    assert_eq!(checked.divisibilities, vec![1]);

    let continuation = continue_circular_coordinate(
        &graph,
        &coordinate,
        &graph,
        CircularCoordinateParams::default(),
    )
    .unwrap();
    let pair = CircularCoordinateArtifact::from_continuation(
        &graph,
        &coordinate,
        &graph,
        &continuation,
        CohomologyLimits::default(),
    )
    .unwrap();
    assert_eq!(pair.summary().states, 2);
    assert!(pair.summary().continuation);
    let pair_bytes = pair.encode().unwrap();
    let (computed, result) = CircularCoordinateArtifact::build_continuation(
        &graph,
        &coordinate,
        &graph,
        CircularCoordinateParams::default(),
    )
    .unwrap();
    assert_eq!(result, continuation);
    assert_eq!(computed.encode().unwrap(), pair_bytes);
    assert!(pair_bytes.len() > single_bytes.len());
    let checked = verify_circular_coordinate(&pair_bytes, CircularProofLimits::default()).unwrap();
    assert_eq!(
        checked.continuation,
        Some(holos_tda_check::VerifiedCircularContinuationKind::Unique)
    );
    assert_eq!(checked.coordinates, 2);
    for index in 0..2 {
        let mut incomplete = pair.clone();
        incomplete.states[index].coordinate = None;
        let bytes = incomplete.encode().unwrap();
        assert!(verify_circular_coordinate(&bytes, CircularProofLimits::default()).is_err());
    }
    let mut wrong_target = pair.clone();
    wrong_target.states[1]
        .coordinate
        .as_mut()
        .unwrap()
        .divisibility += 1;
    let bytes = wrong_target.encode().unwrap();
    assert!(verify_circular_coordinate(&bytes, CircularProofLimits::default()).is_err());

    let mut mutated = single_bytes;
    let middle = mutated.len() / 2;
    mutated[middle] ^= 1;
    assert!(verify_circular_coordinate(&mutated, CircularProofLimits::default()).is_err());
    let mut strict = CircularProofLimits::default();
    strict.max_tolerance = coordinate.tolerance / 2.0;
    assert!(verify_circular_coordinate(&pair_bytes, strict).is_err());

    let mut loose = coordinate.clone();
    loose.tolerance = 1e-6;
    loose.potential[1] += 1e-7;
    loose.phase.clear();
    loose.relative_residual = f64::NAN;
    let bytes = CircularCoordinateArtifact::from_coordinate(&graph, &loose)
        .unwrap()
        .encode()
        .unwrap();
    let mut limits = CircularProofLimits::default();
    let error = verify_circular_coordinate(&bytes, limits).unwrap_err();
    assert!(error.to_string().contains("tolerance"));
    limits.max_tolerance = loose.tolerance;
    verify_circular_coordinate(&bytes, limits).unwrap();

    let mut zero_multiplier = single;
    zero_multiplier.states[0]
        .coordinate
        .as_mut()
        .unwrap()
        .field_multiplier = 0;
    let bytes = zero_multiplier.encode().unwrap();
    let error = verify_circular_coordinate(&bytes, CircularProofLimits::default()).unwrap_err();
    assert!(error.to_string().contains("multiplier"));
}

#[test]
fn checker_rejects_each_coordinate_claim_family() {
    let graph = cycle_graph();
    let explained =
        rips_persistence_with_classes_sparse(&graph, &RipsParams::new(1).with_modulus(47)).unwrap();
    let coordinate = circular_coordinate_for_class(
        &graph,
        explained.classes().next().unwrap(),
        CircularCoordinateParams::default(),
    )
    .unwrap();
    let artifact = CircularCoordinateArtifact::from_coordinate(&graph, &coordinate).unwrap();
    let rejects = |candidate: CircularCoordinateArtifact| {
        assert!(
            verify_circular_coordinate(
                &candidate.encode().unwrap(),
                CircularProofLimits::default(),
            )
            .is_err()
        );
    };

    let mut candidate = artifact.clone();
    candidate.modulus = 4;
    rejects(candidate);
    let mut candidate = artifact.clone();
    candidate.scale = f64::NAN;
    rejects(candidate);
    let mut candidate = artifact.clone();
    candidate.tolerance = 1.0;
    rejects(candidate);
    let mut candidate = artifact.clone();
    candidate.states[0].vertex_count += 1;
    rejects(candidate);
    let mut candidate = artifact.clone();
    candidate.states[0].edges.pop();
    rejects(candidate);
    let mut candidate = artifact.clone();
    candidate.states[0].coordinate = None;
    rejects(candidate);

    fn coordinate_of(candidate: &mut CircularCoordinateArtifact) -> &mut CircularCoordinate {
        candidate.states[0].coordinate.as_mut().unwrap()
    }
    let mut candidate = artifact.clone();
    let coordinate = coordinate_of(&mut candidate);
    let mut bytes = *coordinate.space.as_bytes();
    bytes[0] ^= 1;
    coordinate.space = crate::CohomologySpaceId::from_bytes(bytes);
    rejects(candidate);
    let mut candidate = artifact.clone();
    coordinate_of(&mut candidate).field_multiplier = 2;
    rejects(candidate);
    let mut candidate = artifact.clone();
    coordinate_of(&mut candidate).divisibility += 1;
    rejects(candidate);
    let mut candidate = artifact.clone();
    coordinate_of(&mut candidate).source[0].coefficient = 2;
    rejects(candidate);
    let mut candidate = artifact.clone();
    coordinate_of(&mut candidate).integral[0].coefficient += 1;
    rejects(candidate);
    let mut candidate = artifact.clone();
    coordinate_of(&mut candidate).class[0].coefficient = 2;
    rejects(candidate);
    let mut candidate = artifact;
    coordinate_of(&mut candidate).potential[0] = 0.25;
    rejects(candidate);
}

fn disconnected_graph() -> SparseDistanceMatrix {
    SparseDistanceMatrix::from_triplets(
        8,
        &[
            (0, 1, 1.0),
            (1, 2, 1.0),
            (2, 3, 1.0),
            (0, 3, 1.0),
            (4, 5, 1.0),
            (5, 6, 1.0),
            (4, 6, 1.0),
        ],
    )
    .unwrap()
}

#[test]
fn constructors_reject_invalid_coordinate_claims() {
    let graph = disconnected_graph();
    let explained =
        rips_persistence_with_classes_sparse(&graph, &RipsParams::new(1).with_modulus(47)).unwrap();
    let params = CircularCoordinateParams::default();
    let coordinate =
        circular_coordinate_for_class(&graph, explained.classes().next().unwrap(), params).unwrap();
    let continuation = continue_circular_coordinate(&graph, &coordinate, &graph, params).unwrap();
    let bind = |old: &CircularCoordinate, saved: &crate::CircularCoordinateContinuation| {
        CircularCoordinateArtifact::from_continuation(&graph, old, &graph, saved, params.cohomology)
    };
    let rejects = |claim: &str, change: fn(&mut CircularCoordinate)| {
        let mut old = coordinate.clone();
        change(&mut old);
        let mut saved = continuation.clone();
        change(saved.coordinate.as_mut().unwrap());
        let single = CircularCoordinateArtifact::from_coordinate(&graph, &old);
        let built = CircularCoordinateArtifact::build_continuation(&graph, &old, &graph, params);
        assert!(single.is_err(), "single coordinate accepted {claim}");
        assert!(built.is_err(), "computed continuation accepted {claim}");
        assert!(
            bind(&old, &continuation).is_err(),
            "old state accepted {claim}"
        );
        assert!(
            bind(&coordinate, &saved).is_err(),
            "new state accepted {claim}"
        );
    };
    rejects("zero multiplier", |c| c.field_multiplier = 0);
    rejects("wrong multiplier", |c| c.field_multiplier = 2);
    rejects("wrong divisibility", |c| c.divisibility += 1);
    rejects("wrong reduction", |c| c.integral[0].coefficient *= 2);
    rejects("nonclosed lift", |c| {
        // A multiple of the modulus around the triangle preserves reduction and divergence.
        for (u, v, coefficient) in [(4, 5, 47), (4, 6, -47), (5, 6, 47)] {
            c.integral
                .push(crate::IntegralCocycleTerm { u, v, coefficient });
        }
    });
    rejects("short potential", |c| c.potential.clear());
    rejects("nonfinite potential", |c| c.potential[1] = f64::NAN);
    rejects("excess residual", |c| c.potential[1] += 0.25);
    rejects("negative zero at a root", |c| c.potential[4] = -0.0);
    rejects("wrong gauge at an isolated vertex", |c| {
        c.potential[7] = 1.0
    });
    rejects("zero tolerance", |c| c.tolerance = 0.0);
    rejects("nonfinite tolerance", |c| c.tolerance = f64::NAN);
}

#[test]
fn checker_enforces_each_circular_collection_limit() {
    let graph = disconnected_graph();
    let explained =
        rips_persistence_with_classes_sparse(&graph, &RipsParams::new(1).with_modulus(47)).unwrap();
    let coordinate = circular_coordinate_for_class(
        &graph,
        explained.classes().next().unwrap(),
        CircularCoordinateParams::default(),
    )
    .unwrap();
    let bytes = CircularCoordinateArtifact::from_coordinate(&graph, &coordinate)
        .unwrap()
        .encode()
        .unwrap();
    let rejects = |limits: CircularProofLimits| {
        assert!(verify_circular_coordinate(&bytes, limits).is_err());
    };

    let mut limits = CircularProofLimits::default();
    limits.proof.max_bytes = bytes.len() - 1;
    rejects(limits);
    let mut limits = CircularProofLimits::default();
    limits.proof.max_snapshots = 0;
    rejects(limits);
    let mut limits = CircularProofLimits::default();
    limits.proof.max_vertices = graph.len() - 1;
    rejects(limits);
    let mut limits = CircularProofLimits::default();
    limits.proof.max_edges = graph.edges().count() - 1;
    rejects(limits);
    let mut limits = CircularProofLimits::default();
    limits.proof.max_triangles = 0;
    rejects(limits);
    let mut limits = CircularProofLimits::default();
    limits.proof.max_terms = 0;
    rejects(limits);

    // Seven edges and one triangle have 2 * 7 + 3 incidences.
    limits.proof.max_terms = 17;
    verify_circular_coordinate(&bytes, limits).unwrap();
    limits.proof.max_terms = 16;
    let error = verify_circular_coordinate(&bytes, limits).unwrap_err();
    assert!(
        error.to_string().contains("cohomology incidence count"),
        "{error}"
    );
    let mut limits = CircularProofLimits::default();
    limits.max_tolerance = coordinate.tolerance / 2.0;
    rejects(limits);
}

#[test]
fn checker_counts_triangles_across_both_circular_states() {
    let graph = disconnected_graph();
    let explained =
        rips_persistence_with_classes_sparse(&graph, &RipsParams::new(1).with_modulus(47)).unwrap();
    let params = CircularCoordinateParams::default();
    let source =
        circular_coordinate_for_class(&graph, explained.classes().next().unwrap(), params).unwrap();
    let (pair, _) =
        CircularCoordinateArtifact::build_continuation(&graph, &source, &graph, params).unwrap();
    let bytes = pair.encode().unwrap();
    let mut limits = CircularProofLimits::default();
    limits.proof.max_triangles = 1;
    assert!(verify_circular_coordinate(&bytes, limits).is_err());
    limits.proof.max_triangles = 2;
    verify_circular_coordinate(&bytes, limits).unwrap();
}

#[test]
fn checker_accepts_cycle_artifacts_across_small_sizes() {
    for vertices in 4..=32 {
        let mut edges = (0..vertices - 1)
            .map(|u| (u, u + 1, 1.0))
            .collect::<Vec<_>>();
        edges.push((0, vertices - 1, 1.0));
        let graph = SparseDistanceMatrix::from_triplets(vertices, &edges).unwrap();
        let explained =
            rips_persistence_with_classes_sparse(&graph, &RipsParams::new(1).with_modulus(47))
                .unwrap();
        let coordinate = circular_coordinate_for_class(
            &graph,
            explained.classes().next().unwrap(),
            CircularCoordinateParams::default(),
        )
        .unwrap();
        let bytes = CircularCoordinateArtifact::from_coordinate(&graph, &coordinate)
            .unwrap()
            .encode()
            .unwrap();
        verify_circular_coordinate(&bytes, CircularProofLimits::default()).unwrap();
    }
}

#[test]
fn checker_reconstructs_each_continuation_status() {
    let old_graph = SparseDistanceMatrix::from_triplets(
        8,
        &[(0, 1, 1.0), (1, 2, 1.0), (2, 3, 1.0), (0, 3, 1.0)],
    )
    .unwrap();
    let explained =
        rips_persistence_with_classes_sparse(&old_graph, &RipsParams::new(1).with_modulus(5))
            .unwrap();
    let old_coordinate = circular_coordinate_for_class(
        &old_graph,
        explained.classes().next().unwrap(),
        CircularCoordinateParams::default(),
    )
    .unwrap();
    let cases = [
        (
            SparseDistanceMatrix::from_triplets(8, &[(0, 1, 1.0), (1, 2, 1.0), (2, 3, 1.0)])
                .unwrap(),
            holos_tda_check::VerifiedCircularContinuationKind::NoNonzeroContinuation,
        ),
        (
            SparseDistanceMatrix::from_triplets(
                8,
                &[
                    (0, 1, 1.0),
                    (1, 2, 1.0),
                    (2, 3, 1.0),
                    (0, 3, 1.0),
                    (0, 2, 1.0),
                ],
            )
            .unwrap(),
            holos_tda_check::VerifiedCircularContinuationKind::NoExtension,
        ),
        (
            SparseDistanceMatrix::from_triplets(
                8,
                &[(4, 5, 1.0), (5, 6, 1.0), (6, 7, 1.0), (4, 7, 1.0)],
            )
            .unwrap(),
            holos_tda_check::VerifiedCircularContinuationKind::Ambiguous,
        ),
    ];
    for (new_graph, expected) in cases {
        let continuation = continue_circular_coordinate(
            &old_graph,
            &old_coordinate,
            &new_graph,
            CircularCoordinateParams::default(),
        )
        .unwrap();
        let artifact = CircularCoordinateArtifact::from_continuation(
            &old_graph,
            &old_coordinate,
            &new_graph,
            &continuation,
            CohomologyLimits::default(),
        )
        .unwrap();
        let checked =
            verify_circular_coordinate(&artifact.encode().unwrap(), CircularProofLimits::default())
                .unwrap();
        assert_eq!(checked.continuation, Some(expected));
        assert_eq!(checked.coordinates, 1);
        assert_eq!(
            checked.ambiguity_rank > 0,
            expected == holos_tda_check::VerifiedCircularContinuationKind::Ambiguous
        );
        let mut changed = artifact.clone();
        changed.continuation.as_mut().unwrap().kind = CohomologyContinuationKind::Unique;
        assert!(
            verify_circular_coordinate(&changed.encode().unwrap(), CircularProofLimits::default(),)
                .is_err()
        );
        if expected == holos_tda_check::VerifiedCircularContinuationKind::Ambiguous {
            let mut claim = continuation;
            claim.topology.ambiguity.clear();
            assert!(
                CircularCoordinateArtifact::from_continuation(
                    &old_graph,
                    &old_coordinate,
                    &new_graph,
                    &claim,
                    CohomologyLimits::default(),
                )
                .is_err()
            );
            let mut changed = artifact;
            changed.continuation.as_mut().unwrap().ambiguity.clear();
            assert!(
                verify_circular_coordinate(
                    &changed.encode().unwrap(),
                    CircularProofLimits::default(),
                )
                .is_err()
            );
        }
    }
}

#[test]
fn checker_accepts_a_nonunit_continued_class_vector() {
    let graph = cycle_graph();
    let explained =
        rips_persistence_with_classes_sparse(&graph, &RipsParams::new(1).with_modulus(47)).unwrap();
    let mut coordinate = circular_coordinate_for_class(
        &graph,
        explained.classes().next().unwrap(),
        CircularCoordinateParams::default(),
    )
    .unwrap();
    for term in &mut coordinate.source {
        term.coefficient = term.coefficient * 2 % 47;
    }
    for term in &mut coordinate.integral {
        term.coefficient *= 2;
    }
    for term in &mut coordinate.class {
        term.coefficient = term.coefficient * 2 % 47;
    }
    for value in &mut coordinate.potential {
        *value *= 2.0;
    }
    coordinate.divisibility *= 2;
    let continuation = continue_circular_coordinate(
        &graph,
        &coordinate,
        &graph,
        CircularCoordinateParams::default(),
    )
    .unwrap();
    let artifact = CircularCoordinateArtifact::from_continuation(
        &graph,
        &coordinate,
        &graph,
        &continuation,
        CohomologyLimits::default(),
    )
    .unwrap();
    let checked =
        verify_circular_coordinate(&artifact.encode().unwrap(), CircularProofLimits::default())
            .unwrap();
    assert_eq!(checked.coordinates, 2);
    assert_eq!(checked.divisibilities, vec![2, 2]);
    assert_eq!(
        checked.continuation,
        Some(holos_tda_check::VerifiedCircularContinuationKind::Unique)
    );
}

#[test]
fn constructors_reject_a_changed_class_or_continuation() {
    let graph = cycle_graph();
    let explained =
        rips_persistence_with_classes_sparse(&graph, &RipsParams::new(1).with_modulus(47)).unwrap();
    let params = CircularCoordinateParams::default();
    let coordinate =
        circular_coordinate_for_class(&graph, explained.classes().next().unwrap(), params).unwrap();
    let continuation = continue_circular_coordinate(&graph, &coordinate, &graph, params).unwrap();
    let build = |claim: &crate::CircularCoordinateContinuation| {
        CircularCoordinateArtifact::from_continuation(
            &graph,
            &coordinate,
            &graph,
            claim,
            params.cohomology,
        )
    };
    let mut changed = coordinate.clone();
    changed.class[0].coefficient = 47 - changed.class[0].coefficient;
    assert!(CircularCoordinateArtifact::from_coordinate(&graph, &changed).is_err());
    assert!(
        CircularCoordinateArtifact::build_continuation(&graph, &changed, &graph, params).is_err()
    );
    let mut changed = continuation.clone();
    changed.topology.old[0].coefficient = 47 - changed.topology.old[0].coefficient;
    assert!(build(&changed).is_err());
    let mut changed = continuation.clone();
    changed.coordinate.as_mut().unwrap().source.clear();
    assert!(build(&changed).is_err());
    let mut changed = continuation;
    changed.topology.kind = CohomologyContinuationKind::NoExtension;
    changed.topology.new.clear();
    changed.coordinate = None;
    assert!(build(&changed).is_err());
}
