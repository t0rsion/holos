use std::ffi::OsString;

use super::{
    BipersistenceProofLimits, CircularProofLimits, ProofBar, ProofLimits, bipersistence_limits,
    class_summary, interval_summary, parse_max_tolerance, read_artifact, run_circular,
    run_persistent_coordinate, verify_persistent_coordinate,
};

const CIRCULAR_ARTIFACT: &[u8] = include_bytes!("fixtures/circular-tolerance-1e-6.hcc");
const PERSISTENT_COORDINATE_ARTIFACT: &[u8] =
    include_bytes!("fixtures/persistent-tolerance-1e-6.hsph");

fn max_tolerance(value: &str) -> Vec<OsString> {
    vec![OsString::from("--max-tolerance"), OsString::from(value)]
}

#[test]
fn circular_runner_requires_an_explicit_tolerance_override() {
    let default = run_circular("holos-check", CIRCULAR_ARTIFACT, &[]);
    assert!(default.is_err(), "the default checker cap must reject 1e-6");

    let arguments = max_tolerance("1e-6");
    let explicit = run_circular("holos-check", CIRCULAR_ARTIFACT, &arguments);
    assert!(
        explicit.is_ok(),
        "the explicit checker cap should accept 1e-6"
    );
}

#[test]
fn persistent_coordinate_runner_requires_an_explicit_tolerance_override() {
    let default = run_persistent_coordinate("holos-check", PERSISTENT_COORDINATE_ARTIFACT, &[]);
    assert!(default.is_err(), "the default checker cap must reject 1e-6");

    let arguments = max_tolerance("1e-6");
    let explicit =
        run_persistent_coordinate("holos-check", PERSISTENT_COORDINATE_ARTIFACT, &arguments);
    assert!(
        explicit.is_ok(),
        "the explicit checker cap should accept 1e-6"
    );
}

#[test]
fn persistent_summary_identifies_the_checked_class_in_a_coordinate() {
    let mut limits = CircularProofLimits::default();
    limits.max_tolerance = 1e-6;
    let checked = verify_persistent_coordinate(PERSISTENT_COORDINATE_ARTIFACT, limits).unwrap();
    assert_eq!(
        class_summary(checked.class()),
        "interval [1, infinity), threshold 1, space 0, basis 0, multiplicity 1, class ID \
         b83066c325eb444545515b14dc5b3c66bed4062c172ecb4b5b994e9ed642dc78"
    );
}

#[test]
fn persistent_summary_excludes_death_and_distinguishes_thresholds() {
    let interval = ProofBar {
        dimension: 1,
        birth: 1.0,
        death: 2.0,
    };
    for (threshold, label) in [
        (Some(3.5), "3.5"),
        (Some(f64::INFINITY), "infinity"),
        (None, "none"),
    ] {
        assert_eq!(
            interval_summary(interval, threshold),
            format!("interval [1, 2), threshold {label}")
        );
    }
}

#[test]
fn max_tolerance_requires_a_finite_positive_value() {
    for value in ["NaN", "-1", "0", "inf", "-inf"] {
        let arguments = max_tolerance(value);
        let error =
            parse_max_tolerance("holos-check", "a circular coordinate", &arguments).unwrap_err();
        assert!(
            error.contains("--max-tolerance must be a finite number greater than zero"),
            "{value}: {error}"
        );
    }
}

#[test]
fn runners_reject_nonfinite_and_negative_overrides() {
    for value in ["NaN", "-1"] {
        let arguments = max_tolerance(value);
        let circular_error =
            run_circular("holos-check", CIRCULAR_ARTIFACT, &arguments).unwrap_err();
        assert!(
            circular_error.contains("--max-tolerance must be a finite number greater than zero"),
            "{value}: {circular_error}"
        );
        let persistent_error =
            run_persistent_coordinate("holos-check", PERSISTENT_COORDINATE_ARTIFACT, &arguments)
                .unwrap_err();
        assert!(
            persistent_error.contains("--max-tolerance must be a finite number greater than zero"),
            "{value}: {persistent_error}"
        );
    }
}

#[test]
fn max_tolerance_defaults_to_the_checker_limit() {
    assert_eq!(
        parse_max_tolerance("holos-check", "a circular coordinate", &[]).unwrap(),
        1e-8
    );
}

#[test]
fn bipersistence_limits_apply_the_shared_tolerance_option_to_nested_coordinates() {
    let default = bipersistence_limits("holos-check", &[]).unwrap();
    assert_eq!(default.circular.max_tolerance, 1e-8);

    let explicit = bipersistence_limits("holos-check", &max_tolerance("1e-6")).unwrap();
    assert_eq!(explicit.circular.max_tolerance, 1e-6);
}

#[test]
fn all_artifacts_share_the_reader_byte_limit() {
    let maximum = ProofLimits::default().max_bytes;
    assert_eq!(maximum, BipersistenceProofLimits::default().proof.max_bytes);
    assert_eq!(maximum, CircularProofLimits::default().proof.max_bytes);
}

#[test]
fn check_file_size_before_reading_and_bound_streams_without_a_size() {
    let mut stream = CIRCULAR_ARTIFACT;
    assert!(read_artifact(&mut stream, 33, 32).is_err());
    assert_eq!(stream.len(), CIRCULAR_ARTIFACT.len());
    assert!(read_artifact(&mut stream, 0, 32).is_err());
    assert_eq!(stream.len(), CIRCULAR_ARTIFACT.len() - 33);
    let (_, bytes) = read_artifact(CIRCULAR_ARTIFACT, 0, CIRCULAR_ARTIFACT.len()).unwrap();
    assert_eq!(bytes, CIRCULAR_ARTIFACT);
}

#[test]
fn reject_unknown_formats_after_the_header() {
    let mut input = &b"unknown format and payload"[..];
    assert!(read_artifact(&mut input, 0, 1024).is_err());
    assert_eq!(input, b"format and payload");
}
