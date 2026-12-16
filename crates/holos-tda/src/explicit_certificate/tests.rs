use super::*;
use crate::{
    FilteredSimplex, FlagComplexParams, RipsParams, SparseDistanceMatrix, rips_persistence_sparse,
};

fn cycle_complex() -> FilteredSimplicialComplex<ScalarGrade> {
    let zero = ScalarGrade::new(0.0).unwrap();
    let one = ScalarGrade::new(1.0).unwrap();
    FilteredSimplicialComplex::new(
        vec![0, 1, 2, 3],
        vec![
            (0..4)
                .map(|vertex| FilteredSimplex::new(vec![vertex], zero))
                .collect(),
            vec![
                FilteredSimplex::new(vec![0, 1], one),
                FilteredSimplex::new(vec![0, 3], one),
                FilteredSimplex::new(vec![1, 2], one),
                FilteredSimplex::new(vec![2, 3], one),
            ],
            Vec::new(),
        ],
    )
    .unwrap()
}

fn check_bar_limit(complex: &FilteredSimplicialComplex<ScalarGrade>, dim: usize, bars: usize) {
    let exact = CertificateLimits {
        max_bars: bars,
        ..CertificateLimits::default()
    };
    let certificate = ExplicitReductionCertificate::build(complex, dim, 2, exact).unwrap();
    let bytes = certificate.encode(exact).unwrap();
    let decoded = ExplicitReductionCertificate::decode(&bytes, exact).unwrap();
    assert_eq!(decoded.diagram().bars.len(), bars);
    let mut proof_limits = holos_tda_check::ProofLimits::default();
    proof_limits.max_bars = bars;
    let checked = holos_tda_check::verify_explicit_persistence(&bytes, proof_limits).unwrap();
    assert_eq!(checked.bars.len(), bars);

    if bars == 0 {
        return;
    }
    let below = CertificateLimits {
        max_bars: bars - 1,
        ..exact
    };
    proof_limits.max_bars = below.max_bars;
    assert!(holos_tda_check::verify_explicit_persistence(&bytes, proof_limits).is_err());
    assert!(ExplicitReductionCertificate::decode(&bytes, below).is_err());
    assert!(ExplicitReductionCertificate::build(complex, dim, 2, below).is_err());
    assert!(certificate.verify(below).is_err());
    assert!(certificate.encode(below).is_err());
}

#[test]
fn explicit_bar_limit_allows_an_empty_diagram_at_zero() {
    let complex = FilteredSimplicialComplex::new(vec![], vec![vec![], vec![]]).unwrap();
    check_bar_limit(&complex, 0, 0);
}

#[test]
fn explicit_bar_limit_counts_an_isolated_vertex() {
    let vertex = FilteredSimplex::new(vec![0], ScalarGrade::new(0.0).unwrap());
    let complex = FilteredSimplicialComplex::new(vec![0], vec![vec![vertex], Vec::new()]).unwrap();
    check_bar_limit(&complex, 0, 1);
}

#[test]
fn explicit_bar_limit_counts_all_dimensions_together() {
    check_bar_limit(&cycle_complex(), 1, 5);
}

#[test]
fn explicit_dimension_rejects_an_unrepresentable_coface_dimension() {
    let limits = CertificateLimits {
        max_dimension: usize::MAX,
        ..CertificateLimits::default()
    };
    assert!(ExplicitReductionCertificate::build(&cycle_complex(), usize::MAX, 2, limits).is_err());
}

#[test]
fn explicit_cycle_has_one_essential_h1_class() {
    let certificate =
        ExplicitReductionCertificate::build(&cycle_complex(), 1, 3, CertificateLimits::default())
            .unwrap();
    assert_eq!(certificate.diagram().in_dim(1).count(), 1);
    assert!(
        certificate
            .diagram()
            .in_dim(1)
            .next()
            .unwrap()
            .is_essential()
    );
    certificate.verify(CertificateLimits::default()).unwrap();
}

#[test]
fn explicit_flag_certificate_matches_the_implicit_engine() {
    let graph = SparseDistanceMatrix::from_triplets(
        4,
        &[
            (0, 1, 1.0),
            (1, 2, 1.0),
            (2, 3, 1.0),
            (0, 3, 1.0),
            (0, 2, 2.0),
            (1, 3, 2.0),
        ],
    )
    .unwrap();
    let complex = FilteredSimplicialComplex::from_flag_graph(
        &graph,
        &[0, 1, 2, 3],
        FlagComplexParams {
            max_dimension: 2,
            threshold: None,
            limits: crate::ComplexLimits::default(),
        },
    )
    .unwrap();
    let implicit = rips_persistence_sparse(&graph, &RipsParams::new(1).with_modulus(5)).unwrap();
    let limits = CertificateLimits {
        max_bars: implicit.bars.len(),
        ..CertificateLimits::default()
    };
    let explicit = ExplicitReductionCertificate::build(&complex, 1, 5, limits).unwrap();
    assert!(diagrams_equal(explicit.diagram(), &implicit));
}

#[test]
fn explicit_artifact_round_trips_and_rejects_mutation() {
    let certificate =
        ExplicitReductionCertificate::build(&cycle_complex(), 1, 2, CertificateLimits::default())
            .unwrap();
    let mut bytes = certificate.encode(CertificateLimits::default()).unwrap();
    let decoded =
        ExplicitReductionCertificate::decode(&bytes, CertificateLimits::default()).unwrap();
    assert!(diagrams_equal(certificate.diagram(), decoded.diagram()));
    let checked = holos_tda_check::verify_explicit_persistence(
        &bytes,
        holos_tda_check::ProofLimits::default(),
    )
    .unwrap();
    assert_eq!(checked.max_homology_dimension, 1);
    assert_eq!(checked.modulus, 2);
    assert_eq!(checked.bars.len(), certificate.diagram().bars.len());
    bytes[20] ^= 1;
    assert!(ExplicitReductionCertificate::decode(&bytes, CertificateLimits::default()).is_err());
}

#[test]
fn explicit_encode_preserves_proof_and_digest_error_precedence() {
    let byte_limited = CertificateLimits {
        max_bytes: 0,
        ..CertificateLimits::default()
    };
    let mut bad_proof =
        ExplicitReductionCertificate::build(&cycle_complex(), 1, 2, CertificateLimits::default())
            .unwrap();
    bad_proof.columns[0].last_mut().unwrap().terms.remove(0);
    let proof_error = bad_proof.encode(byte_limited).unwrap_err();
    assert!(
        proof_error
            .message()
            .starts_with("dimension 1 reduction repeats pivot ")
    );

    let mut bad_digest =
        ExplicitReductionCertificate::build(&cycle_complex(), 1, 2, CertificateLimits::default())
            .unwrap();
    bad_digest.digest[0] ^= 1;
    let digest_error = bad_digest.encode(byte_limited).unwrap_err();
    assert_eq!(
        digest_error.message(),
        "explicit certificate digest does not match"
    );
}

#[test]
fn independent_checker_rejects_a_resealed_duplicate_pivot() {
    let mut certificate =
        ExplicitReductionCertificate::build(&cycle_complex(), 1, 2, CertificateLimits::default())
            .unwrap();
    // The last column closes the square. Removing the first edge leaves its boundary.
    let closing = certificate.columns[0].last_mut().unwrap();
    assert_eq!(closing.terms.remove(0).index, 0);
    let mut bytes = wire::encode_payload(&certificate).unwrap();
    bytes.extend_from_slice(&certificate.compute_digest().unwrap());
    let error =
        holos_tda_check::verify_explicit_persistence(&bytes, Default::default()).unwrap_err();
    assert_eq!(
        error.message(),
        "explicit dimension 1 repeats a reduced pivot"
    );
}

#[test]
fn row_builder_checks_every_face_before_taking_the_skeleton() {
    let limits = CertificateLimits::default();
    let mut rows = vec![
        (vec![2], 0.0),
        (vec![3], 0.0),
        (vec![7], 0.0),
        (vec![2, 3], 1.0),
        (vec![2, 7], 1.0),
        (vec![3, 7], 1.0),
    ];
    let build = |rows| ExplicitReductionCertificate::from_simplices(rows, 0, 3, limits);
    let without = build(rows.clone()).unwrap();
    rows.push((vec![2, 3, 7], 1.0));
    rows.reverse();
    let with = build(rows.clone()).unwrap();
    assert_eq!(
        with.encode(limits).unwrap(),
        without.encode(limits).unwrap()
    );
    rows[0].1 = 0.5;
    assert!(build(rows).is_err());
}

#[test]
fn a_single_oversize_row_cannot_allocate_a_group_per_vertex() {
    let rows = [((0..=usize::BITS as usize).collect(), 0.0)];
    let error =
        ExplicitReductionCertificate::from_simplices(rows, 1, 2, CertificateLimits::default())
            .unwrap_err();
    assert!(error.message().contains("too many faces"));
}

#[test]
fn row_limit_stops_the_iterator_before_the_next_simplex() {
    let limits = CertificateLimits {
        max_vertices: 1,
        ..CertificateLimits::default()
    };
    let rows = [(vec![2], 0.0), (vec![5], 0.0)]
        .into_iter()
        .chain(std::iter::once_with(|| {
            panic!("read beyond the vertex limit")
        }));
    let error = ExplicitReductionCertificate::from_simplices(rows, 1, 2, limits).unwrap_err();
    assert!(error.message().contains("dimension 0 exceeds"));
}

#[test]
fn sparse_labels_use_only_two_vertex_rows() {
    let limits = CertificateLimits {
        max_vertices: 2,
        ..CertificateLimits::default()
    };
    let rows = [
        (vec![0], 0.0),
        (vec![usize::MAX], 0.0),
        (vec![0, usize::MAX], 1.0),
    ];
    let proof = ExplicitReductionCertificate::from_simplices(rows, 0, 47, limits).unwrap();
    let bytes = proof.encode(limits).unwrap();
    ExplicitReductionCertificate::decode(&bytes, limits).unwrap();
    holos_tda_check::verify_explicit_persistence(&bytes, Default::default()).unwrap();
}

#[test]
fn large_dimension_limit_accepts_a_small_explicit_proof() {
    let limits = CertificateLimits {
        max_dimension: usize::MAX,
        ..CertificateLimits::default()
    };
    let certificate = ExplicitReductionCertificate::build(&cycle_complex(), 1, 3, limits).unwrap();
    let bytes = certificate.encode(limits).unwrap();
    let mut checker = holos_tda_check::ProofLimits::default();
    checker.max_dimension = usize::MAX;
    let checked = holos_tda_check::verify_explicit_persistence(&bytes, checker);
    let decoded = ExplicitReductionCertificate::decode(&bytes, limits);
    assert!(
        decoded.is_ok() && checked.is_ok(),
        "{:?}, {:?}",
        decoded.err(),
        checked.err()
    );
}
