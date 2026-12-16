use std::path::Path;
use std::process::{self, Command, Output};
use std::{fs, thread};

use holos_tda_check::{
    BipersistenceProofLimits, CircularProofLimits, verify_bipersistence,
    verify_bipersistence_with_source, verify_persistent_coordinate,
};
use sha2::{Digest, Sha256};

const COORDINATE: &[u8] = include_bytes!("../src/main/fixtures/persistent-tolerance-1e-6.hsph");
const CIRCULAR: &[u8] = include_bytes!("../src/main/fixtures/circular-tolerance-1e-6.hcc");
const CLASS_JSON: &str = concat!(
    r#"{"format":"holos-checked-h1-v1","vertex_count":8,"edge_count":8,"modulus":47,"#,
    r#""threshold":1,"birth":1,"death":"inf","scale":1,"#,
    r#""space_index":0,"multiplicity":1,"basis_index":0,"#,
    r#""group_id":"905187ad5a06a7d87c741c275b926c6597209622543189d9ff7c7c74003b0813","#,
    r#""class_id":"b83066c325eb444545515b14dc5b3c66bed4062c172ecb4b5b994e9ed642dc78"}"#,
    "\n"
);

fn run(bytes: &[u8], args: &str) -> Output {
    let name = format!("holos-check-{}-{:?}", process::id(), thread::current().id());
    let path = Path::new(env!("CARGO_TARGET_TMPDIR")).join(name);
    fs::write(&path, bytes).unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_holos-check"))
        .arg(&path)
        .args(args.split_ascii_whitespace())
        .output()
        .unwrap();
    fs::remove_file(path).unwrap();
    output
}

#[test]
fn help_after_the_path_needs_no_valid_proof() {
    let output = run(&[], "--help");
    assert!(output.status.success());
    let help = String::from_utf8(output.stdout).unwrap();
    assert!(help.contains("HOLOSEXP, --emit diagram"));
    assert!(help.contains("--emit simplices"));
    assert!(help.contains("--emit class-json"));
    reject(COORDINATE, "--emit --help");
}

fn emit(bytes: &[u8], args: &str) -> String {
    let output = run(bytes, args);
    assert!(output.status.success(), "{args}: {output:?}");
    String::from_utf8(output.stdout).unwrap()
}

fn reject(bytes: &[u8], args: &str) {
    let output = run(bytes, args);
    assert_eq!(output.status.code(), Some(1), "{args}: {output:?}");
    assert!(output.stdout.is_empty(), "{args}: {output:?}");
}

fn nested_class() -> &'static [u8] {
    // The nested class follows its eight-byte length after the header and tolerance.
    let length = u64::from_be_bytes(COORDINATE[19..27].try_into().unwrap()) as usize;
    &COORDINATE[27..27 + length]
}

#[test]
fn class_and_coordinate_emit_the_same_checked_data() {
    let class = nested_class();
    let length = class.len();
    let cycle = "0 1 1\n0 7 46\n1 2 1\n2 3 1\n3 4 1\n4 5 1\n5 6 1\n6 7 1\n";
    let source = "# vertex-count 8\n0 1 1\n0 7 1\n1 2 1\n2 3 1\n3 4 1\n4 5 1\n5 6 1\n6 7 1\n";
    // The last cycle coefficient precedes the eight-byte bounding-chain count.
    let mut open_cycle = class.to_vec();
    let (payload, digest) = open_cycle.split_at_mut(length - 32);
    payload.last_chunk_mut::<12>().unwrap()[3] = 2;
    digest.copy_from_slice(&Sha256::digest(payload));
    for (mode, expected) in [
        ("cycle", cycle),
        ("cocycle", "4 5 1\n"),
        ("source", source),
        ("class-json", CLASS_JSON),
    ] {
        let option = format!("--emit {mode}");
        let first = format!("{option} --max-tolerance 1e-6");
        let last = format!("--max-tolerance 1e-6 {option}");
        assert_eq!(emit(class, &option), expected);
        assert_eq!(emit(COORDINATE, &first), expected);
        assert_eq!(emit(COORDINATE, &last), expected);
        reject(&class[..length - 1], &option);
        reject(&open_cycle, &option);
        reject(class, &first);
        reject(class, &format!("{option} {option}"));
    }
    reject(class, "--emit phases");
    reject(class, "--emit component-phases");
}

#[test]
fn class_json_distinguishes_omitted_and_infinite_thresholds() {
    // The threshold follows the class header and eight source edges.
    let tag = 31 + 8 * 24;
    for (threshold, value) in [(Some(f64::INFINITY), "\"inf\""), (None, "null")] {
        let mut class = nested_class().to_vec();
        if let Some(threshold) = threshold {
            class[tag + 1..tag + 9].copy_from_slice(&threshold.to_be_bytes());
        } else {
            class[tag] = 0;
            class.drain(tag + 1..tag + 9);
        }
        let len = class.len() - 32;
        let (payload, digest) = class.split_at_mut(len);
        digest.copy_from_slice(&Sha256::digest(payload));
        let expected = CLASS_JSON.replace("\"threshold\":1", &format!("\"threshold\":{value}"));
        assert_eq!(emit(&class, "--emit class-json"), expected);
    }
}

#[test]
fn phase_rows_match_the_checked_coordinate() {
    let mut limits = CircularProofLimits::default();
    limits.max_tolerance = 1e-6;
    let checked = verify_persistent_coordinate(COORDINATE, limits).unwrap();
    let rows = emit(COORDINATE, "--max-tolerance 1e-6 --emit phases");
    assert_eq!(emit(COORDINATE, "--emit phases --max-tolerance 1e-6"), rows);
    let mut lines = rows.lines();
    for (vertex, expected) in checked.phase().into_iter().enumerate() {
        let (label, phase) = lines.next().unwrap().split_once(' ').unwrap();
        assert_eq!(label, vertex.to_string());
        assert_eq!(phase.parse::<f64>().unwrap(), expected);
    }
    assert!(lines.next().is_none());
}

#[test]
fn single_state_coordinates_emit_only_source_phases() {
    for artifact in [CIRCULAR, COORDINATE] {
        let rows = emit(artifact, "--emit phases --max-tolerance 1e-6");
        let tagged = emit(artifact, "--max-tolerance 1e-6 --emit component-phases");
        assert_eq!(rows.lines().count(), 8);
        let mut components = tagged.lines();
        for (vertex, line) in rows.lines().enumerate() {
            let (label, phase) = line.split_once(' ').unwrap();
            assert_eq!(label, vertex.to_string());
            assert_eq!(components.next().unwrap(), format!("{vertex} 0 {phase}"));
        }
        assert!(components.next().is_none());
        for mode in ["continued-phases", "continued-component-phases"] {
            reject(artifact, &format!("--emit {mode} --max-tolerance 1e-6"));
        }
    }
}

#[test]
fn all_outputs_require_the_whole_coordinate_to_pass() {
    // Change the last potential and restore the digest so the residual check fails.
    let mut invalid = COORDINATE.to_vec();
    let (payload, digest) = invalid.split_at_mut(COORDINATE.len() - 32);
    payload.last_chunk_mut::<8>().unwrap().fill(0);
    digest.copy_from_slice(&Sha256::digest(payload));
    for mode in [
        "cycle",
        "cocycle",
        "phases",
        "component-phases",
        "source",
        "class-json",
    ] {
        reject(COORDINATE, &format!("--emit {mode}"));
        reject(COORDINATE, &format!("--emit {mode} --max-tolerance 1e-7"));
        reject(&invalid, &format!("--emit {mode} --max-tolerance 1e-6"));
    }
    for mode in ["cycle", "cocycle", "source", "class-json"] {
        reject(CIRCULAR, &format!("--emit {mode} --max-tolerance 1e-6"));
    }
    for mode in ["phases", "component-phases"] {
        reject(CIRCULAR, &format!("--emit {mode}"));
        reject(CIRCULAR, &format!("--emit {mode} --max-tolerance 1e-7"));
    }
}

#[test]
fn malformed_emit_options_leave_stdout_empty() {
    for args in [
        "--emit",
        "--emit unknown",
        "--emit cycle --emit cycle",
        "--emit cocycle --emit cycle",
        "--emit phases --emit cycle",
        "--emit phases --emit component-phases",
        "--emit source --emit source",
        "--emit cycle --emit source",
        "--emit cycle --max-tolerance 1e-6",
    ] {
        reject(COORDINATE, &format!("--max-tolerance 1e-6 {args}"));
    }
}

fn grid(diagonal: f64, rectangle_rank: u64) -> Vec<u8> {
    fn words(values: &[u64]) -> Vec<u8> {
        values
            .iter()
            .flat_map(|value| value.to_be_bytes())
            .collect()
    }

    // The only grade contains the path 0-1-2 and an isolated vertex 3.
    // The space ID uses scale zero and an empty H1 basis.
    let modulus = 5u32.to_be_bytes();
    let graph = Sha256::new()
        .chain_update(b"holos-active-flag-graph-v1")
        .chain_update(words(&[4, 0, 0, 1, 1, 2]))
        .finalize();
    let space = Sha256::new()
        .chain_update(b"holos-cohomology-space-v1")
        .chain_update(words(&[4, 1, 0]))
        .chain_update(modulus)
        .chain_update(graph)
        .chain_update(0u64.to_be_bytes())
        .finalize();

    let mut bytes = b"HOLOSBP\0\0\x02\x01".to_vec();
    bytes.extend(words(&[4, 3]));
    for (u, v, weight) in [(0, 1, 0.25), (0, 2, diagonal), (1, 2, 1.0)] {
        bytes.extend(words(&[u, v, weight.to_bits()]));
    }
    bytes.extend(1f64.to_be_bytes());
    bytes.extend(modulus);
    bytes.extend(words(&[1, 1f64.to_bits(), 1, 0]));
    bytes.extend(words(&[1, 0, 0]));
    bytes.extend(space);
    bytes.extend(words(&[0, 0]));
    bytes.extend(words(&[1, 0, 0, 0, 0, rectangle_rank]));
    bytes.extend(words(&[0, 0, 0]));
    let digest = Sha256::new()
        .chain_update(b"holos-bipersistence-v2")
        .chain_update(&bytes)
        .finalize();
    bytes.extend(digest);
    bytes
}

#[test]
fn grid_source_keeps_isolates_and_edges_above_the_last_scale() {
    let limits = BipersistenceProofLimits::default();
    for diagonal in [2.25, f64::from_bits(2.25f64.to_bits() + 1)] {
        let bytes = grid(diagonal, 0);
        let (summary, edges) = verify_bipersistence_with_source(&bytes, limits).unwrap();
        assert_eq!(summary, verify_bipersistence(&bytes, limits).unwrap());
        assert_eq!((summary.vertices, summary.edges), (4, 3));
        assert_eq!(edges[1].value().to_bits(), diagonal.to_bits());
        let expected = format!("# vertex-count 4\n0 1 0.25\n0 2 {diagonal}\n1 2 1\n");
        assert_eq!(emit(&bytes, "--emit source"), expected);
        assert_eq!(emit(&bytes, "--emit source --max-tolerance 1e-6"), expected);
        assert_eq!(emit(&bytes, "--max-tolerance 1e-6 --emit source"), expected);
    }
}

#[test]
fn grid_source_requires_full_replay_and_respects_limits() {
    let bytes = grid(2.25, 0);
    let mut limits = BipersistenceProofLimits::default();
    limits.proof.max_edges = 2;
    assert!(verify_bipersistence_with_source(&bytes, limits).is_err());
    reject(&grid(2.25, 1), "--emit source");
    reject(&grid(0.75, 0), "--emit source");
    reject(&bytes[..bytes.len() - 1], "--emit source");
    for args in [
        "--emit cycle",
        "--emit cocycle",
        "--emit class-json",
        "--emit phases",
        "--emit component-phases",
        "--emit source --emit source",
        "--max-tolerance NaN --emit source",
    ] {
        reject(&bytes, args);
    }
}

#[test]
fn grid_source_rejects_noncanonical_weights() {
    for weight in [-0.0, -1.0, f64::NAN, f64::INFINITY] {
        let bytes = grid(weight, 0);
        let error = verify_bipersistence_with_source(&bytes, BipersistenceProofLimits::default())
            .unwrap_err();
        assert!(error.message().contains("source edges"), "{error}");
        reject(&bytes, "--emit source");
    }
}
