use sha2::{Digest, Sha256};

use super::*;

use crate::{CertificateLimits, RipsParams, SparseDistanceMatrix};
#[cfg(holos_repository_tests)]
use holos_tda_check::{ProofLimits, verify_persistent_class};

fn square(with_diagonals: bool) -> SparseDistanceMatrix {
    weighted_square(1.0, with_diagonals.then_some(2.0), 4)
}

fn weighted_square(
    edge_weight: f64,
    diagonal_weight: Option<f64>,
    vertex_count: usize,
) -> SparseDistanceMatrix {
    let mut edges = vec![
        (0, 1, edge_weight),
        (1, 2, edge_weight),
        (2, 3, edge_weight),
        (0, 3, edge_weight),
    ];
    if let Some(weight) = diagonal_weight {
        edges.extend([(0, 2, weight), (1, 3, weight)]);
    }
    SparseDistanceMatrix::from_triplets(vertex_count, &edges).unwrap()
}

fn full_reduction_bytes(
    input: &SparseDistanceMatrix,
    params: &RipsParams,
    certificate: &crate::ReductionCertificate,
    space: &crate::PersistentClassSpace,
    class: &crate::PersistentClass,
) -> Vec<u8> {
    let limits = CertificateLimits::default();
    let witness = crate::certificate::cycle_witness_from_certificate(
        certificate,
        input,
        params.threshold.unwrap_or(f64::INFINITY),
        params.modulus,
        &space.critical_pairs,
        &class.cocycle,
        limits,
    )
    .unwrap();
    let mut artifact = PersistentClassArtifact {
        source: input.clone(),
        threshold: params.threshold,
        class: class.clone(),
        critical_pair: witness.pair,
        cycle: witness
            .cycle
            .into_iter()
            .map(|(u, v, coefficient)| PersistenceCycleTerm { u, v, coefficient })
            .collect(),
        bounding_chain: witness
            .bounding_chain
            .into_iter()
            .map(|(vertices, coefficient)| PersistenceTriangleTerm {
                vertices,
                coefficient,
            })
            .collect(),
    };
    artifact.cycle.sort_unstable();
    artifact.bounding_chain.sort_unstable();
    artifact.encode(limits).unwrap()
}

#[test]
fn streamed_artifact_matches_the_full_reduction_for_every_tied_class() {
    let mut edges = Vec::new();
    for (offset, finite) in [(0, true), (4, true), (8, false)] {
        for (u, v, weight) in square(finite).edges() {
            edges.push((u + offset, v + offset, weight));
        }
    }
    let input = SparseDistanceMatrix::from_triplets(13, &edges).unwrap();
    for modulus in [2, 5, 47, 32749] {
        for threshold in [1.0, 2.0] {
            let params = RipsParams::new(1)
                .with_modulus(modulus)
                .with_threshold(threshold);
            assert_full_bytes(&input, &params, 3);
        }
    }
    assert_full_bytes(&theta_graph(), &RipsParams::new(1).with_modulus(47), 2);
}

fn assert_full_bytes(input: &SparseDistanceMatrix, params: &RipsParams, class_count: usize) {
    let limits = CertificateLimits::default();
    let full = crate::ReductionCertificate::build(input, params, limits).unwrap();
    let routed = params
        .clone()
        .with_factorization(crate::GraphFactorization::Force);
    let profile = crate::rips_persistence_with_classes_sparse(input, &routed).unwrap();
    assert_eq!(profile.class_count(), class_count);
    let bits = |bar: &crate::Bar| (bar.dim, bar.birth.to_bits(), bar.death.to_bits());
    assert!(
        full.diagram()
            .bars
            .iter()
            .map(bits)
            .eq(profile.diagram.bars.iter().map(bits))
    );
    let mut request = routed;
    request.max_dim = 2;
    for (index, space) in profile.spaces.iter().enumerate() {
        for class in &space.basis {
            let expected = full_reduction_bytes(input, params, &full, space, class);
            let artifact =
                PersistentClassArtifact::build(input, &request, index, class.basis_index, limits)
                    .unwrap();
            assert_eq!(artifact.encode(limits).unwrap(), expected);
            let selected =
                PersistentClassArtifact::build_for_class(input, &request, class, limits).unwrap();
            assert_eq!(selected.encode(limits).unwrap(), expected);
            #[cfg(holos_repository_tests)]
            assert_checker_matches(&artifact);
        }
    }
}

fn theta_graph() -> SparseDistanceMatrix {
    SparseDistanceMatrix::from_triplets(
        6,
        &[
            (0, 1, 1.0),
            (1, 2, 1.0),
            (2, 3, 1.0),
            (0, 3, 1.0),
            (1, 4, 1.0),
            (2, 5, 1.0),
            (4, 5, 1.0),
        ],
    )
    .unwrap()
}

#[test]
fn finite_artifact_contains_a_normalized_cycle_and_chain() {
    let input = square(true);
    let params = RipsParams::new(1).with_threshold(2.0).with_modulus(5);
    let artifact =
        PersistentClassArtifact::build(&input, &params, 0, 0, CertificateLimits::default())
            .unwrap();
    assert_eq!(artifact.class().interval.birth.to_bits(), 1.0f64.to_bits());
    assert_eq!(artifact.class().interval.death.to_bits(), 2.0f64.to_bits());
    assert!(!artifact.cycle().is_empty());
    assert!(!artifact.bounding_chain().is_empty());
    assert!(artifact.cycle().windows(2).all(|pair| pair[0] < pair[1]));
    assert!(
        artifact
            .bounding_chain()
            .windows(2)
            .all(|pair| pair[0] < pair[1])
    );
    assert_eq!(artifact.critical_pair().death.as_ref().unwrap().value, 2.0);
    assert_eq!(artifact.critical_pair().birth.vertices, [0, 1]);
    assert_eq!(
        artifact.critical_pair().death.as_ref().unwrap().vertices,
        [0, 1, 3]
    );
    assert_eq!(
        artifact
            .bounding_chain()
            .iter()
            .map(|term| term.vertices)
            .collect::<Vec<_>>(),
        [[0, 1, 3], [1, 2, 3]]
    );
}

#[test]
fn essential_artifact_omits_the_bounding_chain() {
    let input = square(false);
    let params = RipsParams::new(1).with_threshold(1.0).with_modulus(5);
    let artifact =
        PersistentClassArtifact::build(&input, &params, 0, 0, CertificateLimits::default())
            .unwrap();
    assert!(artifact.class().interval.death.is_infinite());
    assert!(artifact.critical_pair().death.is_none());
    assert!(artifact.bounding_chain().is_empty());
    assert!(!artifact.cycle().is_empty());
}

#[test]
fn record_selects_the_second_vector_in_the_second_space() {
    let cycle = square(false);
    let mut edges = Vec::new();
    for (offset, weight) in [(0, 1.0), (4, 2.0), (8, 2.0)] {
        for (u, v, _) in cycle.edges() {
            edges.push((u + offset, v + offset, weight));
        }
    }
    let input = SparseDistanceMatrix::from_triplets(12, &edges).unwrap();
    let params = RipsParams::new(1).with_modulus(47);
    let limits = CertificateLimits::default();
    let explained = crate::rips_persistence_with_classes_sparse(&input, &params).unwrap();
    let record = &explained.spaces[1].basis[1];
    let selected =
        PersistentClassArtifact::build_for_class(&input, &params, record, limits).unwrap();
    let indexed = PersistentClassArtifact::build(&input, &params, 1, 1, limits).unwrap();
    assert_eq!(selected.class(), record);
    assert_eq!(
        selected.encode(limits).unwrap(),
        indexed.encode(limits).unwrap()
    );
    #[cfg(holos_repository_tests)]
    assert_checker_matches(&selected);
}

#[test]
fn record_must_match_the_recomputed_interval_even_with_consistent_provenance() {
    let input = square(true);
    let params = RipsParams::new(1);
    let limits = CertificateLimits::default();
    let explained = crate::rips_persistence_with_classes_sparse(&input, &params).unwrap();
    let mut record = explained.spaces[0].basis[0].clone();
    let changed = weighted_square(1.0, Some(3.0), 4);
    record.validate_provenance(&changed).unwrap();
    let error =
        PersistentClassArtifact::build_for_class(&changed, &params, &record, limits).unwrap_err();
    assert!(error.message().contains("persistent class group"));

    record.interval.death = 3.0;
    record.provenance.as_mut().unwrap().interval = record.interval;
    record.validate_provenance(&input).unwrap();
    let error =
        PersistentClassArtifact::build_for_class(&input, &params, &record, limits).unwrap_err();
    assert!(error.message().contains("canonical class"));
}

#[test]
fn record_requires_the_same_field_and_active_graph() {
    let input = square(true);
    let params = RipsParams::new(1).with_modulus(5);
    let limits = CertificateLimits::default();
    let explained = crate::rips_persistence_with_classes_sparse(&input, &params).unwrap();
    let record = &explained.spaces[0].basis[0];
    let build = |graph: &SparseDistanceMatrix, params: &RipsParams| {
        PersistentClassArtifact::build_for_class(graph, params, record, limits).unwrap_err()
    };
    let changed = weighted_square(0.5, Some(2.0), 4);
    let error = build(&changed, &params);
    assert!(error.message().contains("different active graph"));
    let error = build(&input, &RipsParams::new(1).with_modulus(3));
    assert!(error.message().contains("selected class uses modulus 5"));
    let below_birth = params.with_threshold(0.5);
    let error = build(&input, &below_birth);
    assert_eq!(
        error,
        PersistentClassArtifact::build(&input, &below_birth, 0, 0, limits).unwrap_err()
    );
    assert!(error.message().contains("no H1 class"));
}

#[test]
fn matching_record_binds_the_supplied_edges_above_the_threshold() {
    let input = square(true);
    let params = RipsParams::new(1).with_threshold(1.0);
    let limits = CertificateLimits::default();
    let original = PersistentClassArtifact::build(&input, &params, 0, 0, limits).unwrap();
    let changed = weighted_square(1.0, Some(3.0), 4);
    let selected =
        PersistentClassArtifact::build_for_class(&changed, &params, original.class(), limits)
            .unwrap();
    assert_eq!(selected.class(), original.class());
    assert_eq!(selected.source().get(0, 2), 3.0);
    assert_ne!(
        selected.encode(limits).unwrap(),
        original.encode(limits).unwrap()
    );
    #[cfg(holos_repository_tests)]
    assert_checker_matches(&selected);
}

#[test]
fn encoded_artifact_hashes_every_preceding_byte() {
    let input = square(true);
    let params = RipsParams::new(1).with_threshold(2.0);
    let artifact =
        PersistentClassArtifact::build(&input, &params, 0, 0, CertificateLimits::default())
            .unwrap();
    let bytes = artifact.encode(CertificateLimits::default()).unwrap();
    assert_eq!(&bytes[..8], b"HOLOSPC\0");
    let payload_len = bytes.len() - 32;
    let expected: [u8; 32] = Sha256::digest(&bytes[..payload_len]).into();
    assert_eq!(&bytes[payload_len..], expected.as_slice());
    let limits = CertificateLimits {
        max_bytes: bytes.len() - 1,
        ..CertificateLimits::default()
    };
    assert!(artifact.encode(limits).is_err());
    let short = PersistentClassArtifact::build(&input, &params, 0, 0, limits).unwrap_err();
    assert!(short.to_string().contains("byte limit"));
    let exact = CertificateLimits {
        max_bytes: bytes.len(),
        ..limits
    };
    let accepted = PersistentClassArtifact::build(&input, &params, 0, 0, exact).unwrap();
    assert_eq!(accepted.encode(exact).unwrap(), bytes);
}

#[test]
#[cfg(holos_repository_tests)]
fn encoded_finite_and_essential_artifacts_replay_with_all_claim_fields() {
    for (input, params) in [
        (
            square(true),
            RipsParams::new(1).with_threshold(2.0).with_modulus(2),
        ),
        (
            square(false),
            RipsParams::new(1).with_threshold(1.0).with_modulus(2),
        ),
    ] {
        let artifact =
            PersistentClassArtifact::build(&input, &params, 0, 0, CertificateLimits::default())
                .unwrap();
        assert_checker_matches(&artifact);
    }
}

#[test]
#[cfg(holos_repository_tests)]
fn repeated_interval_basis_classes_replay_individually() {
    let input = SparseDistanceMatrix::from_triplets(
        8,
        &[
            (0, 1, 1.0),
            (1, 2, 1.0),
            (2, 3, 1.0),
            (0, 3, 1.0),
            (0, 2, 2.0),
            (1, 3, 2.0),
            (4, 5, 1.0),
            (5, 6, 1.0),
            (6, 7, 1.0),
            (4, 7, 1.0),
            (4, 6, 2.0),
            (5, 7, 2.0),
        ],
    )
    .unwrap();
    let params = RipsParams::new(1).with_threshold(2.0).with_modulus(2);
    let explained = crate::rips_persistence_with_classes_sparse(&input, &params).unwrap();
    assert_eq!(explained.spaces.len(), 1);
    assert_eq!(explained.spaces[0].basis.len(), 2);
    for basis_index in 0..explained.spaces[0].basis.len() {
        let artifact = PersistentClassArtifact::build(
            &input,
            &params,
            0,
            basis_index,
            CertificateLimits::default(),
        )
        .unwrap();
        assert_checker_matches(&artifact);
    }
}

#[test]
#[cfg(holos_repository_tests)]
fn same_component_equal_interval_group_replays_at_odd_prime() {
    let input = theta_graph();
    let params = RipsParams::new(1).with_threshold(1.0).with_modulus(47);
    let explained = crate::rips_persistence_with_classes_sparse(&input, &params).unwrap();
    assert_eq!(explained.spaces.len(), 1);
    assert_eq!(explained.spaces[0].basis.len(), 2);
    assert_eq!(
        explained.spaces[0].basis[0].group_id,
        explained.spaces[0].basis[1].group_id
    );
    assert_ne!(
        explained.spaces[0].basis[0].id,
        explained.spaces[0].basis[1].id
    );
    for basis_index in 0..explained.spaces[0].basis.len() {
        let artifact = PersistentClassArtifact::build(
            &input,
            &params,
            0,
            basis_index,
            CertificateLimits::default(),
        )
        .unwrap();
        // Both basis cocycles pair nontrivially with the first cycle.
        assert_eq!(artifact.critical_pair().birth.vertices, [0, 1]);
        assert_checker_matches(&artifact);
    }
}

#[test]
#[cfg(holos_repository_tests)]
fn distinct_classes_can_share_a_birth_cycle() {
    let input = theta_graph();
    let params = RipsParams::new(1).with_threshold(1.0).with_modulus(2);
    let [a, b] = [0, 1].map(|index| {
        let artifact =
            PersistentClassArtifact::build(&input, &params, 0, index, CertificateLimits::default())
                .unwrap();
        assert_checker_matches(&artifact);
        artifact
    });
    assert_eq!(a.class().group_id, b.class().group_id);
    assert_ne!(a.class().id, b.class().id);
    assert_eq!(a.critical_pair(), b.critical_pair());
    assert_eq!(a.cycle(), b.cycle());
}

#[test]
#[cfg(holos_repository_tests)]
fn replay_rejects_a_killed_birth_with_the_same_weight_as_the_essential_birth() {
    let input = SparseDistanceMatrix::from_triplets(
        5,
        &[
            (0, 1, 0.5),
            (1, 2, 0.5),
            (2, 3, 1.0),
            (0, 3, 1.0),
            (2, 4, 1.0),
            (0, 4, 1.0),
            (3, 4, 2.0),
        ],
    )
    .unwrap();
    let limits = CertificateLimits::default();
    let params = RipsParams::new(1).with_modulus(5);
    let mut artifact = PersistentClassArtifact::build(&input, &params, 1, 0, limits).unwrap();
    assert_eq!(artifact.critical_pair().birth.vertices, [0, 4]);
    assert_checker_matches(&artifact);

    // The other square has the same boundary and pairing at the terminal scale.
    artifact.critical_pair.birth.vertices[1] = 3;
    for term in &mut artifact.cycle {
        if term.v == 4 {
            term.v = 3;
        }
    }
    wire::validate_for_build(&artifact, limits).unwrap();
    let bytes = artifact.encode(limits).unwrap();
    let error = verify_persistent_class(&bytes, ProofLimits::default()).unwrap_err();
    assert_eq!(
        error.message(),
        "persistent-class critical pair is absent from its group"
    );
}

#[test]
#[cfg(holos_repository_tests)]
fn producer_keeps_an_above_threshold_destroyer_out_of_an_essential_pair() {
    let input = weighted_square(1.0, Some(3.0), 4);
    let params = RipsParams::new(1).with_threshold(2.0).with_modulus(47);
    let artifact =
        PersistentClassArtifact::build(&input, &params, 0, 0, CertificateLimits::default())
            .unwrap();
    assert_eq!(artifact.source().num_edges(), 6);
    assert!(artifact.class().interval.death.is_infinite());
    assert!(artifact.critical_pair().death.is_none());
    assert_checker_matches(&artifact);
}

#[test]
#[cfg(holos_repository_tests)]
fn producer_binds_isolates_and_canonical_threshold_forms() {
    for (input, threshold, birth, vertices) in [
        (weighted_square(1.0, None, 6), 1.0f64, 1.0f64, 6),
        (weighted_square(0.0, None, 4), 0.0f64, 0.0f64, 4),
        (weighted_square(1.0, None, 4), f64::INFINITY, 1.0f64, 4),
    ] {
        let params = RipsParams::new(1)
            .with_threshold(threshold)
            .with_modulus(47);
        let artifact =
            PersistentClassArtifact::build(&input, &params, 0, 0, CertificateLimits::default())
                .unwrap();
        assert_eq!(artifact.source().len(), vertices);
        assert_eq!(artifact.class().interval.birth.to_bits(), birth.to_bits());
        assert!(artifact.class().interval.death.is_infinite());
        assert_checker_matches(&artifact);

        if threshold == 1.0 && vertices == 6 {
            let mut bytes = artifact.encode(CertificateLimits::default()).unwrap();
            let payload_len = bytes.len() - 32;
            let scale_offset = 31 + artifact.source().num_edges() * 24 + 9 + 32 + 32 + 8 + 8 + 8;
            bytes[scale_offset..scale_offset + 8]
                .copy_from_slice(&(1.0 + f64::EPSILON).to_bits().to_be_bytes());
            reseal(&mut bytes);
            assert_eq!(bytes.len() - 32, payload_len);
            assert!(verify_persistent_class(&bytes, ProofLimits::default()).is_err());
        }
    }
}

#[test]
#[cfg(holos_repository_tests)]
fn sampled_small_graphs_cover_every_native_class() {
    let mut state = 0x72a4_16d3_9b8c_50efu64;
    let mut next = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state
    };
    for n in 3..=5 {
        for _ in 0..24 {
            let mut triplets = Vec::new();
            for u in 0..n {
                for v in u + 1..n {
                    if next() % 3 != 0 {
                        triplets.push((u, v, (1 + next() % 3) as f64));
                    }
                }
            }
            let input = SparseDistanceMatrix::from_triplets(n, &triplets).unwrap();
            let params = RipsParams::new(1).with_threshold(3.0).with_modulus(3);
            let explained = crate::rips_persistence_with_classes_sparse(&input, &params).unwrap();
            for (space_index, space) in explained.spaces.iter().enumerate() {
                for basis_index in 0..space.basis.len() {
                    let artifact = PersistentClassArtifact::build(
                        &input,
                        &params,
                        space_index,
                        basis_index,
                        CertificateLimits::default(),
                    )
                    .unwrap();
                    assert_checker_matches(&artifact);
                }
            }
        }
    }
}

#[test]
#[cfg(holos_repository_tests)]
fn rehashed_source_mutation_does_not_validate_the_old_class() {
    let artifact = PersistentClassArtifact::build(
        &square(true),
        &RipsParams::new(1).with_threshold(2.0),
        0,
        0,
        CertificateLimits::default(),
    )
    .unwrap();
    let mut bytes = artifact.encode(CertificateLimits::default()).unwrap();
    let payload_len = bytes.len() - 32;
    let source_first_weight = 31 + 16;
    bytes[source_first_weight..source_first_weight + 8]
        .copy_from_slice(&3.0f64.to_bits().to_be_bytes());
    reseal(&mut bytes);
    assert_eq!(bytes.len() - 32, payload_len);
    assert!(verify_persistent_class(&bytes, ProofLimits::default()).is_err());
}

#[test]
fn preflight_rejects_collapse_and_source_limits() {
    let input = square(true);
    let collapse = RipsParams::new(1).with_edge_collapse();
    assert!(
        PersistentClassArtifact::build(&input, &collapse, 0, 0, CertificateLimits::default(),)
            .is_err()
    );

    let limits = CertificateLimits {
        max_edges: 1,
        ..CertificateLimits::default()
    };
    assert!(PersistentClassArtifact::build(&input, &RipsParams::new(1), 0, 0, limits,).is_err());
}

#[cfg(holos_repository_tests)]
fn reseal(bytes: &mut [u8]) {
    let payload_len = bytes.len() - 32;
    let digest: [u8; 32] = Sha256::digest(&bytes[..payload_len]).into();
    bytes[payload_len..].copy_from_slice(&digest);
}

#[cfg(holos_repository_tests)]
fn assert_checker_matches(artifact: &PersistentClassArtifact) {
    let bytes = artifact.encode(CertificateLimits::default()).unwrap();
    let checked = verify_persistent_class(&bytes, ProofLimits::default()).unwrap();
    assert_eq!(checked.vertex_count(), artifact.source().len());
    assert_eq!(checked.threshold(), artifact.threshold());
    assert_eq!(checked.modulus(), artifact.class().cocycle.modulus);
    assert_eq!(checked.group_id(), artifact.class().group_id.as_bytes());
    assert_eq!(checked.class_id(), artifact.class().id.as_bytes());
    assert_eq!(checked.basis_index(), artifact.class().basis_index);
    assert_eq!(
        checked.interval().birth.to_bits(),
        artifact.class().interval.birth.to_bits()
    );
    assert_eq!(
        checked.interval().death.to_bits(),
        artifact.class().interval.death.to_bits()
    );
    assert_eq!(
        checked.scale().to_bits(),
        artifact.class().cocycle.scale.to_bits()
    );
    let source: Vec<_> = artifact.source().edges().collect();
    assert_eq!(checked.source().len(), source.len());
    for (edge, &(u, v, value)) in checked.source().iter().zip(&source) {
        assert_eq!((edge.u(), edge.v()), (u, v));
        assert_eq!(edge.value().to_bits(), value.to_bits());
    }
    assert_eq!(
        checked.cocycle().len(),
        artifact.class().cocycle.terms.len()
    );
    for (actual, expected) in checked
        .cocycle()
        .iter()
        .zip(&artifact.class().cocycle.terms)
    {
        assert_eq!(
            (actual.u(), actual.v(), actual.coefficient()),
            (expected.u, expected.v, expected.coefficient)
        );
    }
    let pair = checked.critical_pair();
    let expected_birth: [usize; 2] = artifact
        .critical_pair()
        .birth
        .vertices
        .as_slice()
        .try_into()
        .unwrap();
    assert_eq!(pair.birth(), expected_birth);
    let expected_death: Option<[usize; 3]> = artifact
        .critical_pair()
        .death
        .as_ref()
        .map(|simplex| simplex.vertices.as_slice().try_into().unwrap());
    assert_eq!(pair.death(), expected_death);
    assert_eq!(checked.cycle().len(), artifact.cycle().len());
    for (actual, expected) in checked.cycle().iter().zip(artifact.cycle()) {
        assert_eq!(
            (actual.u(), actual.v(), actual.coefficient()),
            (expected.u, expected.v, expected.coefficient)
        );
    }
    assert_eq!(
        checked.bounding_chain().len(),
        artifact.bounding_chain().len()
    );
    for (actual, expected) in checked
        .bounding_chain()
        .iter()
        .zip(artifact.bounding_chain())
    {
        assert_eq!(actual.vertices(), expected.vertices);
        assert_eq!(actual.coefficient(), expected.coefficient);
    }
}

#[test]
fn h1_selection_does_not_expand_the_requested_dimension() {
    // The octahedron on vertices 4 through 9 contributes an essential H2 bar.
    let mut edges: Vec<_> = square(true).edges().collect();
    for u in 4..10 {
        for v in u + 1..10 {
            if u / 2 != v / 2 {
                edges.push((u, v, 1.0));
            }
        }
    }
    let input = SparseDistanceMatrix::from_triplets(10, &edges).unwrap();
    let params = RipsParams::new(2).with_threshold(2.0);
    let profile = crate::rips_persistence_with_classes_sparse(&input, &params).unwrap();
    assert_eq!(profile.diagram.in_dim(2).count(), 1);
    let limits = CertificateLimits::default();
    let record = &profile.spaces[0].basis[0];
    let selected =
        PersistentClassArtifact::build_for_class(&input, &params, record, limits).unwrap();
    let params = RipsParams::new(usize::MAX).with_threshold(2.0);
    let artifact = PersistentClassArtifact::build(&input, &params, 0, 0, limits).unwrap();
    assert_eq!(artifact.class().interval.dim, 1);
    assert_eq!(
        artifact.encode(limits).unwrap(),
        selected.encode(limits).unwrap()
    );
}

#[test]
fn replay_a_clipped_essential_record_on_its_full_source() {
    let input = square(true);
    let params = RipsParams::new(1).with_threshold(1.1);
    let limits = CertificateLimits::default();
    let clipped = crate::rips_persistence_with_classes_sparse(&square(false), &params).unwrap();
    let record = &clipped.spaces[0].basis[0];
    let proof = PersistentClassArtifact::build_for_class(&input, &params, record, limits).unwrap();
    assert_eq!(proof.threshold(), Some(1.0));
    assert_eq!(proof.class(), record);
    assert_eq!(proof.source().num_edges(), 6);
    #[cfg(holos_repository_tests)]
    assert_checker_matches(&proof);
    let sparse =
        PersistentClassArtifact::build_for_class(&square(false), &params, record, limits).unwrap();
    assert_eq!(sparse.threshold(), params.threshold);
    let changed = weighted_square(1.0, Some(1.05), 4);
    assert!(PersistentClassArtifact::build_for_class(&changed, &params, record, limits).is_err());
}

#[test]
fn tied_group_selection_and_limits_match_the_full_reduction() {
    let mut edges: Vec<_> = square(false).edges().collect();
    edges.extend(square(false).edges().map(|(u, v, d)| (u + 4, v + 4, d)));
    let input = SparseDistanceMatrix::from_triplets(8, &edges).unwrap();
    let params = RipsParams::new(1).with_modulus(5);
    let profile = crate::rips_persistence_with_classes_sparse(&input, &params).unwrap();
    assert_eq!(profile.spaces[0].critical_pairs.len(), 2);
    let record = &profile.spaces[0].basis[1];
    let bars = CertificateLimits {
        max_bars: 1,
        ..CertificateLimits::default()
    };
    let both = CertificateLimits {
        max_terms: 2,
        ..bars
    };
    let build = |basis, limits| PersistentClassArtifact::build(&input, &params, 0, basis, limits);
    let replay = |record: &crate::PersistentClass, limits| {
        PersistentClassArtifact::build_for_class(&input, &params, record, limits)
    };
    assert_eq!(
        build(2, both).unwrap_err().message(),
        "basis index 2 is out of range for space 0. Choose an index from 0 to 1"
    );
    let mut changed = record.clone();
    changed.interval.birth = 0.5;
    changed.provenance.as_mut().unwrap().interval = changed.interval;
    changed.validate_provenance(&input).unwrap();
    assert_eq!(
        replay(&changed, both).unwrap_err().message(),
        "record differs from the input's canonical class"
    );
    assert_eq!(
        build(1, bars).unwrap_err().message(),
        "diagram bar count exceeds its limit 1"
    );
    assert!(
        build(1, both)
            .unwrap_err()
            .message()
            .contains("change-of-basis")
    );
    for limits in [bars, both] {
        let expected = crate::ReductionCertificate::build(&input, &params, limits).unwrap_err();
        assert_eq!(build(1, limits).unwrap_err(), expected);
        assert_eq!(replay(record, limits).unwrap_err(), expected);
    }
    let artifact = build(1, CertificateLimits::default()).unwrap();
    assert_eq!(
        artifact.critical_pair(),
        &profile.spaces[0].critical_pairs[1]
    );
}

#[test]
fn every_transform_and_positive_bar_counts_even_after_the_selected_death() {
    // The square dies at four. The last triangle closes a tetrahedron boundary.
    let input = SparseDistanceMatrix::from_triplets(
        6,
        &[
            (0, 1, 0.0),
            (1, 2, 1.0),
            (2, 3, 2.0),
            (0, 3, 3.0),
            (0, 2, 4.0),
            (1, 3, 5.0),
            (3, 4, 6.0),
            (2, 4, 7.0),
            (1, 4, 8.0),
            (0, 4, 9.0),
        ],
    )
    .unwrap();
    let params = RipsParams::new(1).with_modulus(5).with_threshold(10.0);
    let profile = crate::rips_persistence_with_classes_sparse(&input, &params).unwrap();
    let record = &profile.spaces[0].basis[0];
    assert_eq!(record.interval.death, 4.0);
    let defaults = CertificateLimits::default();
    let full = crate::ReductionCertificate::build(&input, &params, defaults).unwrap();
    let terms: usize = full
        .edge_columns()
        .iter()
        .chain(full.triangle_columns())
        .map(|column| column.terms.len())
        .sum();
    let bars = full.diagram().bars.len();
    assert_eq!(bars, 6);
    let compare = |limits| {
        let expected = full.verify(&input, limits).err();
        let indexed = PersistentClassArtifact::build(&input, &params, 0, 0, limits);
        let replay = PersistentClassArtifact::build_for_class(&input, &params, record, limits);
        assert_eq!(indexed.err(), expected, "{limits:?}");
        assert_eq!(replay.err(), expected, "{limits:?}");
    };
    for max_terms in 2..=terms + 1 {
        compare(CertificateLimits {
            max_terms,
            ..defaults
        });
    }
    for max_bars in 1..=bars + 1 {
        compare(CertificateLimits {
            max_bars,
            ..defaults
        });
    }
    compare(CertificateLimits {
        max_terms: terms,
        max_bars: bars,
        ..defaults
    });
}

#[test]
fn source_limits_use_the_full_graph_and_exact_threshold_encoding() {
    let fits = CertificateLimits {
        max_edges: 2,
        max_bytes: 289,
        ..CertificateLimits::default()
    };
    let check = |edges, cutoff| PersistentClassArtifact::check_source_size(3, edges, cutoff, fits);
    assert_eq!(check(2, false).unwrap(), 289);
    assert!(check(2, true).is_err());
    assert!(check(3, false).is_err());
    let points = [-f64::MAX, 0.0, f64::MAX];
    let matrix = crate::DistanceMatrix::from_flat_points(&points, 1).unwrap();
    let dense = PersistentClassArtifact::distance_source(&matrix, false, fits).unwrap();
    let sparse = PersistentClassArtifact::point_source(&points, 1, 1, false, fits).unwrap();
    for graph in [dense, sparse] {
        assert_eq!(
            graph.edges().collect::<Vec<_>>(),
            [(0, 1, f64::MAX), (1, 2, f64::MAX)]
        );
        assert_eq!(graph.enclosing_radius(), matrix.enclosing_radius());
    }
    assert!(PersistentClassArtifact::point_source(&points, 1, 1, true, fits).is_err());
    assert!(PersistentClassArtifact::distance_source(&matrix, true, fits).is_err());
    assert!(PersistentClassArtifact::point_source(&[0.0; 3], 1, 1, false, fits).is_err());
}

#[test]
fn proof_radius_treats_overflowed_distances_as_absent_pairs() {
    let limits = CertificateLimits {
        max_edges: 0,
        ..CertificateLimits::default()
    };
    for (points, expected) in [
        (vec![], 0.0),
        (vec![2.0], 0.0),
        (vec![-f64::MAX, f64::MAX], f64::INFINITY),
    ] {
        let graph = PersistentClassArtifact::point_source(&points, 1, 1, true, limits).unwrap();
        assert_eq!(graph.enclosing_radius(), expected);
        assert_eq!(graph.len(), points.len());
    }
}

#[test]
#[cfg(holos_repository_tests)]
fn a_large_coordinate_can_leave_an_isolated_vertex_in_a_checked_source() {
    let m = f64::MAX;
    let points = [0., 0., -m, 1., 0., -m, 1., 1., -m, 0., 1., -m, 0., 0., m];
    let limits = CertificateLimits {
        max_edges: 6,
        ..CertificateLimits::default()
    };
    let source = PersistentClassArtifact::point_source(&points, 3, 1, true, limits).unwrap();
    let params = RipsParams::new(1).with_threshold(1.0);
    let class = PersistentClassArtifact::build(&source, &params, 0, 0, limits).unwrap();
    let checked =
        verify_persistent_class(&class.encode(limits).unwrap(), ProofLimits::default()).unwrap();
    assert_eq!(checked.vertex_count(), 5);
    assert_eq!(checked.source().len(), 6);
    assert_eq!(
        checked.check_point_source(&points, 3).unwrap(),
        f64::INFINITY
    );
}

#[test]
fn sparse_source_limits_count_each_undirected_pair_once() {
    let limits = CertificateLimits {
        max_edges: 2,
        ..CertificateLimits::default()
    };
    let build = |weight| {
        PersistentClassArtifact::sparse_source(
            4,
            vec![(0, 1, 0.0), (2, 1, 4.0), (1, 0, -0.0), (1, 2, weight)],
            false,
            limits,
        )
    };
    let graph = build(4.0).unwrap();
    assert_eq!((graph.len(), graph.num_edges()), (4, 2));
    assert_eq!(graph.get(0, 1).to_bits(), 0);
    assert_eq!(graph.get(1, 2), 4.0);
    assert!(
        build(5.0)
            .unwrap_err()
            .to_string()
            .contains("conflicting distances")
    );
    assert!(
        build(f64::INFINITY)
            .unwrap_err()
            .to_string()
            .contains("triplet 3")
    );
}

#[test]
fn preflight_rejects_incompatible_settings_without_a_graph() {
    let params = RipsParams::new(1);
    let mut limits = CertificateLimits::default();
    let check = PersistentClassArtifact::check_parameters;
    check(&params, limits).unwrap();
    assert!(check(&RipsParams::new(0), limits).is_err());
    assert!(check(&params.clone().with_edge_collapse(), limits).is_err());
    limits.max_dimension = 0;
    assert!(check(&params, limits).is_err());
    limits.max_dimension = 1;
    limits.max_bars = 0;
    assert!(check(&params, limits).is_err());
    limits.max_bars = 1;
    limits.max_terms = 1;
    assert!(check(&params, limits).is_err());
    limits.max_terms = 2;
    check(&params, limits).unwrap();
}
