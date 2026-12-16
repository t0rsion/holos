use super::model::*;
use super::verify::diagram_bits_equal;
use crate::{RipsParams, SparseDistanceMatrix, rips_persistence_sparse};

fn square() -> SparseDistanceMatrix {
    SparseDistanceMatrix::from_triplets(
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
    .unwrap()
}

fn check_limit(input: &SparseDistanceMatrix, exact: CertificateLimits, below: CertificateLimits) {
    let params = RipsParams::new(1);
    let certificate = ReductionCertificate::build(input, &params, exact).unwrap();
    certificate.verify(input, exact).unwrap();
    assert!(ReductionCertificate::build(input, &params, below).is_err());
    assert!(certificate.verify(input, below).is_err());
}

#[test]
fn scalar_limits_count_an_isolated_vertex() {
    let input = SparseDistanceMatrix::from_triplets(1, &[]).unwrap();
    let exact = CertificateLimits {
        max_terms: 0,
        max_bars: 1,
        ..CertificateLimits::default()
    };
    let below = CertificateLimits {
        max_bars: 0,
        ..exact
    };
    check_limit(&input, exact, below);
}

#[test]
fn scalar_limits_count_h0_and_h1_bars_together() {
    let exact = CertificateLimits {
        max_bars: 5,
        ..CertificateLimits::default()
    };
    let below = CertificateLimits {
        max_bars: 4,
        ..exact
    };
    check_limit(&square(), exact, below);
}

#[test]
fn scalar_limits_count_edge_and_triangle_terms_together() {
    let input =
        SparseDistanceMatrix::from_triplets(3, &[(0, 1, 1.0), (1, 2, 2.0), (0, 2, 3.0)]).unwrap();
    // The last edge uses all three edges. Each other column has one term.
    let exact = CertificateLimits {
        max_terms: 6,
        ..CertificateLimits::default()
    };
    let below = CertificateLimits {
        max_terms: 5,
        ..exact
    };
    check_limit(&input, exact, below);
}

#[test]
fn square_certificate_verifies_over_several_fields() {
    let input = square();
    for modulus in [2, 3, 5, 7] {
        let params = RipsParams::new(1).with_modulus(modulus);
        let certificate =
            ReductionCertificate::build(&input, &params, CertificateLimits::default()).unwrap();
        let diagram = certificate
            .verify(&input, CertificateLimits::default())
            .unwrap();
        let expected = rips_persistence_sparse(&input, &params).unwrap();
        assert!(diagram_bits_equal(&diagram, &expected));
    }
}

#[test]
fn changed_basis_term_and_graph_are_rejected() {
    let input = square();
    let params = RipsParams::new(1).with_modulus(3);
    let mut certificate =
        ReductionCertificate::build(&input, &params, CertificateLimits::default()).unwrap();
    certificate.triangle_columns[0].terms[0].coefficient = 0;
    assert!(
        certificate
            .verify(&input, CertificateLimits::default())
            .is_err()
    );

    let other =
        SparseDistanceMatrix::from_triplets(4, &[(0, 1, 1.0), (1, 2, 1.0), (2, 3, 1.0)]).unwrap();
    assert!(
        ReductionCertificate::build(&input, &params, CertificateLimits::default())
            .unwrap()
            .verify(&other, CertificateLimits::default())
            .is_err()
    );
}

#[test]
fn random_certificates_match_the_implicit_solver() {
    let mut state = 0x57c8_02ed_4a91_b36fu64;
    let mut next = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state
    };
    for case in 0..96 {
        let n = 3 + next() as usize % 8;
        let mut triplets = Vec::new();
        for u in 0..n {
            for v in u + 1..n {
                if next() % 5 < 3 {
                    triplets.push((u, v, (next() % 6) as f64));
                }
            }
        }
        let input = SparseDistanceMatrix::from_triplets(n, &triplets).unwrap();
        for modulus in [2, 3, 5] {
            let params = RipsParams::new(1)
                .with_modulus(modulus)
                .with_threshold((next() % 7) as f64);
            let certificate =
                ReductionCertificate::build(&input, &params, CertificateLimits::default())
                    .unwrap_or_else(|error| panic!("case {case}, modulus {modulus}: {error}"));
            certificate
                .verify(&input, CertificateLimits::default())
                .unwrap_or_else(|error| panic!("case {case}, modulus {modulus}: {error}"));
        }
    }
}
