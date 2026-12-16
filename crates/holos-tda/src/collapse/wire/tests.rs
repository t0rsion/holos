use super::*;

use crate::DistanceMatrix;
use crate::collapse::collapse_dense;
use crate::collapse::verify::verify_dense_artifact;
use proptest::prelude::*;

fn k4() -> DistanceMatrix {
    DistanceMatrix::from_condensed(vec![1.0; 6]).unwrap()
}

#[test]
fn serial_certificate_round_trips_canonically() {
    let result = collapse_dense(&k4(), None).unwrap();
    let artifact = CollapseArtifact::from_result(&result).unwrap();
    let bytes = artifact.encode().unwrap();
    let decoded = CollapseArtifact::decode(&bytes, DecodeLimits::default()).unwrap();
    assert_eq!(decoded, artifact);
    assert_eq!(decoded.encode().unwrap(), bytes);
}

#[test]
fn output_cannot_gain_an_isolated_vertex() {
    let input = DistanceMatrix::from_condensed(Vec::new()).unwrap();
    let mut result = collapse_dense(&input, None).unwrap();
    result.matrix = crate::SparseDistanceMatrix::from_triplets(2, &[]).unwrap();
    assert!(CollapseArtifact::from_result(&result).is_err());
}

#[test]
fn non_serial_algorithm_versions_are_rejected_as_unknown() {
    let result = collapse_dense(&k4(), None).unwrap();
    let bytes = CollapseArtifact::from_result(&result)
        .unwrap()
        .encode()
        .unwrap();
    for version in [0u32, 2, 3, 99] {
        let mut edited = bytes.clone();
        edited[11..15].copy_from_slice(&version.to_be_bytes());
        let error = CollapseArtifact::decode(&edited, DecodeLimits::default()).unwrap_err();
        assert!(
            error.message().contains("unknown algorithm version"),
            "{}",
            error.message()
        );
    }
}

#[test]
fn the_wire_version_with_schedule_fields_is_rejected() {
    let result = collapse_dense(&k4(), None).unwrap();
    let mut bytes = CollapseArtifact::from_result(&result)
        .unwrap()
        .encode()
        .unwrap();
    assert_eq!(&bytes[8..10], &2u16.to_be_bytes());
    bytes[8..10].copy_from_slice(&1u16.to_be_bytes());
    let error = CollapseArtifact::decode(&bytes, DecodeLimits::default()).unwrap_err();
    assert!(
        error.message().contains("unsupported wire version 1"),
        "{}",
        error.message()
    );
}

#[test]
fn truncation_corruption_and_trailing_bytes_are_rejected() {
    let result = collapse_dense(&k4(), None).unwrap();
    let bytes = CollapseArtifact::from_result(&result)
        .unwrap()
        .encode()
        .unwrap();
    for end in 0..bytes.len() {
        assert!(CollapseArtifact::decode(&bytes[..end], DecodeLimits::default()).is_err());
    }
    let mut corrupt = bytes.clone();
    // The input binding starts after the fixed fields of this envelope.
    corrupt[48] ^= 1;
    assert!(CollapseArtifact::decode(&corrupt, DecodeLimits::default()).is_err());

    let mut trailing = bytes;
    trailing.push(0);
    let error = CollapseArtifact::decode(&trailing, DecodeLimits::default()).unwrap_err();
    assert!(error.message().contains("trailing bytes"));
}

#[test]
fn noncanonical_output_records_are_rejected() {
    let matrix =
        crate::SparseDistanceMatrix::from_triplets(4, &[(0, 1, 1.0), (2, 3, 2.0)]).unwrap();
    let result = crate::collapse::collapse_sparse(&matrix, None).unwrap();
    let bytes = CollapseArtifact::from_result(&result)
        .unwrap()
        .encode()
        .unwrap();

    // The two 24-byte output records start after the 128-byte header.
    let mut permuted = bytes.clone();
    let (first, second) = permuted[128..176].split_at_mut(24);
    first.swap_with_slice(second);
    assert!(
        CollapseArtifact::decode(&permuted, DecodeLimits::default())
            .unwrap_err()
            .message()
            .contains("ascending endpoint order")
    );

    let mut negative_zero = bytes;
    negative_zero[144..152].copy_from_slice(&(-0.0f64).to_bits().to_be_bytes());
    assert!(
        CollapseArtifact::decode(&negative_zero, DecodeLimits::default())
            .unwrap_err()
            .message()
            .contains("negative zero")
    );
}

#[test]
fn byte_and_collection_limits_apply_before_success() {
    let result = collapse_dense(&k4(), None).unwrap();
    let bytes = CollapseArtifact::from_result(&result)
        .unwrap()
        .encode()
        .unwrap();
    let limits = DecodeLimits {
        max_bytes: bytes.len() - 1,
        ..DecodeLimits::default()
    };
    assert!(CollapseArtifact::decode(&bytes, limits).is_err());

    let limits = DecodeLimits {
        max_vertices: 3,
        ..DecodeLimits::default()
    };
    assert!(CollapseArtifact::decode(&bytes, limits).is_err());

    let limits = DecodeLimits {
        max_steps: 0,
        ..DecodeLimits::default()
    };
    assert!(CollapseArtifact::decode(&bytes, limits).is_err());
}

#[test]
fn independent_verifier_checks_the_input_binding_and_certificate() {
    let result = collapse_dense(&k4(), None).unwrap();
    let artifact = CollapseArtifact::decode(
        &CollapseArtifact::from_result(&result)
            .unwrap()
            .encode()
            .unwrap(),
        DecodeLimits::default(),
    )
    .unwrap();
    verify_dense_artifact(&k4(), None, &artifact).unwrap();

    let other = DistanceMatrix::from_condensed(vec![2.0; 6]).unwrap();
    let error = verify_dense_artifact(&other, None, &artifact).unwrap_err();
    assert!(
        error.message.contains("artifact binding"),
        "{}",
        error.message
    );

    let mut changed_witness = artifact.clone();
    changed_witness.certificate.steps[0].witnesses[0].1 = 0;
    let error = verify_dense_artifact(&k4(), None, &changed_witness).unwrap_err();
    assert!(error.message.contains("apex"), "{}", error.message);
}

proptest! {
    #[test]
    fn arbitrary_short_envelopes_never_panic(bytes in proptest::collection::vec(any::<u8>(), 0..4096)) {
        let _ = CollapseArtifact::decode(&bytes, DecodeLimits::default());
    }
}
