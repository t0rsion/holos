use super::*;
use serde_json::{Value, json};
use std::fmt::Write as _;

const GRAPH: &str = "0 1 1.5\n1 2 1.5\n2 3 2\n";

fn preflight(input: &TempFile, options: &[&str]) -> Output {
    let mut args = vec![
        "bipersistence",
        input.arg(),
        "--format=sparse",
        "--preflight",
    ];
    args.extend_from_slice(options);
    run(&args)
}

#[test]
fn critical_grid_uses_the_threshold_and_distinct_edge_weights() {
    let input = TempFile::new("critical_grid.spr", GRAPH);
    let out = preflight(&input, &["--threshold", "1.75"]);
    assert!(out.status.success(), "{}", stderr(&out));
    let grid: Value = serde_json::from_slice(&out.stdout).unwrap();
    let limits = holos_tda::BipersistenceLimits::default();
    assert_eq!(grid["grid"], "critical");
    assert_eq!(grid["modulus"], 47);
    assert_eq!(grid["scales"], json!([0, 1.5]));
    assert_eq!(grid["minimum_degrees"], json!([3, 2, 1, 0]));
    assert_eq!(grid["scale_count"], 2);
    assert_eq!(grid["density_count"], 4);
    assert_eq!(grid["nodes"], 8);
    assert_eq!(grid["cover_maps"], 10);
    assert_eq!(grid["max_nodes"], limits.max_nodes);
    assert_eq!(grid["max_cover_maps"], limits.max_cover_maps);
}

#[test]
fn critical_grid_keeps_trailing_isolated_vertices() {
    let input = persistent::essential_graph("grid_isolates.spr");
    let out = preflight(&input, &["--vertex-count", "5"]);
    assert!(out.status.success(), "{}", stderr(&out));
    let grid: Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(grid["minimum_degrees"], json!([4, 3, 2, 1, 0]));

    let artifact = TempFile::new("grid_isolates.hbp", "");
    let out = run(&[
        "bipersistence",
        input.arg(),
        artifact.arg(),
        "--format",
        "sparse",
        "--vertex-count",
        "5",
        "--class",
        "1",
        "4",
        "0",
        "--circular",
    ]);
    assert!(out.status.success(), "{}", stderr(&out));
    let bytes = std::fs::read(artifact.path()).unwrap();
    let checked = verify_bipersistence(&bytes, BipersistenceProofLimits::default()).unwrap();
    assert_eq!(checked.vertices, 5);
    assert_eq!(checked.edges, 4);
    assert_eq!(grid["nodes"], checked.nodes);
    assert_eq!(checked.circular_family_successes, 1);
}

#[test]
fn declared_grid_matches_the_report_and_checked_artifact_at_the_limit() {
    let input = TempFile::new("declared_grid.spr", GRAPH);
    let artifact = TempFile::new("declared_grid.hbp", "");
    let report = TempFile::new("declared_grid.json", "");
    let options = [
        "--scale=-0",
        "--scale=1.5",
        "--minimum-degree=2",
        "--minimum-degree=0",
        "--modulus=2",
        "--max-nodes=4",
    ];
    let out = preflight(&input, &options);
    assert!(out.status.success(), "{}", stderr(&out));
    let grid: Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(grid["grid"], "declared");
    assert_eq!(grid["scales"], json!([0, 1.5]));
    assert_eq!(grid["minimum_degrees"], json!([2, 0]));
    assert_eq!(grid["modulus"], 2);
    assert_eq!(grid["max_nodes"], 4);

    let mut args = vec![
        "bipersistence",
        input.arg(),
        artifact.arg(),
        "--format",
        "sparse",
        "--report",
        report.arg(),
    ];
    args.extend(options);
    let out = run(&args);
    assert!(out.status.success(), "{}", stderr(&out));
    let report: Value = serde_json::from_slice(&std::fs::read(report.path()).unwrap()).unwrap();
    for key in ["scales", "minimum_degrees", "modulus"] {
        assert_eq!(grid[key], report[key]);
    }
    let bytes = std::fs::read(artifact.path()).unwrap();
    let checked = verify_bipersistence(&bytes, BipersistenceProofLimits::default()).unwrap();
    assert_eq!(grid["nodes"], checked.nodes);
    assert_eq!(grid["cover_maps"], checked.cover_maps);
}

#[test]
fn report_distinguishes_circular_families_at_the_same_grade() {
    let input = TempFile::new(
        "two_classes.spr",
        "0 2 1\n0 3 1\n0 4 1\n1 2 1\n1 3 1\n1 4 1\n",
    );
    let artifact = TempFile::new("two_classes.hbp", "");
    let report = TempFile::new("two_classes.json", "");
    let out = run(&[
        "bipersistence",
        input.arg(),
        artifact.arg(),
        "--format=sparse",
        "--scale=0",
        "--scale=1",
        "--minimum-degree=0",
        "--class",
        "1",
        "0",
        "1",
        "--class",
        "1",
        "0",
        "0",
        "--circular",
        "--report",
        report.arg(),
    ]);
    assert!(out.status.success(), "{}", stderr(&out));
    let report: Value = serde_json::from_slice(&std::fs::read(report.path()).unwrap()).unwrap();
    let atlases = report["class_atlases"].as_array().unwrap();
    let families = report["circular_families"].as_array().unwrap();
    assert_eq!(atlases.len(), 2);
    assert_eq!(families.len(), 2);
    for (basis, (atlas, family)) in atlases.iter().zip(families).enumerate() {
        assert_eq!(atlas["base"], json!([1, 0]));
        assert_eq!(atlas["class"], json!([[basis, 1]]));
        assert_eq!(family["base"], atlas["base"]);
        assert_eq!(family["class"], atlas["class"]);
        assert_eq!(family["entries"][0]["grade"], atlas["base"]);
    }
}

#[test]
fn oversize_grid_reports_its_axes_and_preserves_outputs() {
    let input = TempFile::new("oversize_grid.spr", GRAPH);
    let out = preflight(&input, &["--max-nodes=11"]);
    assert!(!out.status.success());
    let grid: Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(grid["scales"], json!([0, 1.5, 2]));
    assert_eq!(grid["nodes"], 12);
    assert_eq!(grid["max_nodes"], 11);
    let artifact = TempFile::new("oversize_grid.hbp", "old artifact");
    let report = TempFile::new("oversize_grid.json", "old report");
    let out = run(&[
        "bipersistence",
        input.arg(),
        artifact.arg(),
        "--format=sparse",
        "--max-nodes=11",
        "--report",
        report.arg(),
    ]);
    assert!(!out.status.success());
    let error = stderr(&out);
    for detail in ["12 nodes", "limit 11", "--scale", "--minimum-degree"] {
        assert!(error.contains(detail), "{error}");
    }
    assert_eq!(
        std::fs::read_to_string(artifact.path()).unwrap(),
        "old artifact"
    );
    assert_eq!(
        std::fs::read_to_string(report.path()).unwrap(),
        "old report"
    );
}

#[test]
fn raising_the_node_limit_preserves_the_cover_limit() {
    let mut edges = String::new();
    for v in 1..=320 {
        writeln!(edges, "0 {v} {v}").unwrap();
    }
    let input = TempFile::new("grid_covers.spr", &edges);
    let out = preflight(&input, &["--max-nodes=105000"]);
    assert!(!out.status.success());
    assert!(
        stderr(&out).contains("cover count exceeds"),
        "{}",
        stderr(&out)
    );
}

#[test]
fn preflight_validates_the_field_and_both_axes() {
    let input = TempFile::new("invalid_grid.spr", GRAPH);
    for (options, message) in [
        (vec!["--modulus=4"], "prime"),
        (vec!["--scale=1"], "both --scale"),
        (
            vec!["--scale=1", "--minimum-degree=2"],
            "minimum degree zero",
        ),
        (
            vec!["--scale=2", "--scale=1", "--minimum-degree=0"],
            "strictly increasing",
        ),
        (
            vec!["--threshold=2", "--scale=1", "--minimum-degree=0"],
            "last scale",
        ),
    ] {
        let out = preflight(&input, &options);
        assert!(!out.status.success());
        assert!(stderr(&out).contains(message), "{}", stderr(&out));
    }
}

#[test]
fn preflight_and_artifact_options_are_mutually_exclusive() {
    let input = TempFile::new("grid_mode.spr", GRAPH);
    let artifact = TempFile::new("grid_mode.hbp", "untouched");
    let out = run(&["bipersistence", input.arg(), "--format=sparse"]);
    assert_eq!(out.status.code(), Some(2));
    for options in [
        vec![artifact.arg()],
        vec!["--report", artifact.arg()],
        vec!["--class", "0", "0", "0"],
    ] {
        let out = preflight(&input, &options);
        assert_eq!(out.status.code(), Some(2), "{}", stderr(&out));
    }
    assert_eq!(
        std::fs::read_to_string(artifact.path()).unwrap(),
        "untouched"
    );
}

#[test]
fn a_zero_terminal_scale_has_one_artifact_encoding() {
    let graph = TempFile::new("terminal_zero.spr", "0 1 0\n1 2 0\n2 3 0\n0 3 0\n");
    let artifact = TempFile::new("terminal_zero.hbp", "");
    let encode = |scale: &str| {
        let result = run(&[
            "bipersistence",
            graph.arg(),
            artifact.arg(),
            "--format=sparse",
            scale,
            "--minimum-degree=0",
            "--threshold=0",
        ]);
        assert!(result.status.success(), "{}", stderr(&result));
        let bytes = std::fs::read(artifact.path()).unwrap();
        verify_bipersistence(&bytes, BipersistenceProofLimits::default()).unwrap();
        bytes
    };
    assert_eq!(encode("--scale=-0"), encode("--scale=0"));
}

#[test]
fn cocycle_selection_keeps_scalar_multiples_and_merges_cohomologous_inputs() {
    let graph = TempFile::new("atlas_scale.spr", "0 1 1\n0 3 1\n1 2 1\n2 3 1\n");
    let basis = TempFile::new("atlas_basis.txt", "3 2 4\n");
    let twice = TempFile::new("atlas_twice.txt", "3 2 -2\n");
    let shifted = TempFile::new("atlas_shifted.txt", "0 1 2\n0 3 2\n2 3 1\n");
    let artifact = TempFile::new("atlas_scale.hbp", "");
    let report = TempFile::new("atlas_scale.json", "");

    for (other, expected) in [(&twice, vec![1, 2]), (&shifted, vec![1])] {
        let out = run(&[
            "bipersistence",
            graph.arg(),
            artifact.arg(),
            "--format=sparse",
            "--modulus=5",
            "--scale=1",
            "--minimum-degree=0",
            "--class-cocycle",
            "0",
            "0",
            basis.arg(),
            "--class-cocycle",
            "0",
            "0",
            other.arg(),
            "--circular",
            "--report",
            report.arg(),
        ]);
        assert!(out.status.success(), "{}", stderr(&out));
        let bytes = std::fs::read(artifact.path()).unwrap();
        let checked = verify_bipersistence(&bytes, BipersistenceProofLimits::default()).unwrap();
        assert_eq!(checked.class_atlases, expected.len());
        assert_eq!(checked.circular_families, expected.len());
        let json: Value = serde_json::from_slice(&std::fs::read(report.path()).unwrap()).unwrap();
        for (i, coefficient) in expected.into_iter().enumerate() {
            let class = json!([[0, coefficient]]);
            assert_eq!(json["class_atlases"][i]["class"], class);
            assert_eq!(json["circular_families"][i]["class"], class);
        }
    }
}

#[test]
fn only_sparse_grid_input_keeps_edges_above_the_last_scale() {
    let points = TempFile::new("grid_edges.csv", "0 0\n3 0\n3 4\n0 4\n");
    let lower = TempFile::new("grid_edges.lower", "3\n5 4\n4 5 3\n");
    let sparse = TempFile::new(
        "grid_edges.spr",
        "0 1 3\n0 2 5\n0 3 4\n1 2 4\n1 3 5\n2 3 3\n",
    );
    for (input, format, edges) in [
        (&points, "point-cloud", 4),
        (&lower, "lower-distance", 4),
        (&sparse, "sparse", 6),
    ] {
        let artifact = TempFile::new("grid_edges.hbp", "");
        let out = run(&[
            "bipersistence",
            input.arg(),
            artifact.arg(),
            "--format",
            format,
            "--scale=4",
            "--minimum-degree=0",
            "--class",
            "0",
            "0",
            "0",
        ]);
        assert!(out.status.success(), "{format}: {}", stderr(&out));
        let bytes = std::fs::read(artifact.path()).unwrap();
        let checked = verify_bipersistence(&bytes, BipersistenceProofLimits::default()).unwrap();
        assert_eq!(checked.vertices, 4, "{format}");
        assert_eq!(checked.edges, edges, "{format}");
        assert_eq!(checked.class_atlases, 1, "{format}");
    }
}

#[test]
fn exported_cocycle_selects_a_grid_family_with_a_checked_tolerance() {
    let graph = persistent::essential_graph("grid_export.spr");
    let rows = TempFile::new("grid_export.cocycle", "");
    let artifact = TempFile::new("grid_export.hbp", "");
    let export = run(&[
        "cohomology",
        graph.arg(),
        "--format=sparse",
        "--at=1",
        "--homology-dim=1",
        "--modulus=5",
        "--basis=0",
        "--cocycle",
        rows.arg(),
    ]);
    assert!(export.status.success(), "{}", stderr(&export));
    let mut args = vec![
        "bipersistence",
        graph.arg(),
        artifact.arg(),
        "--format=sparse",
        "--scale=1",
        "--minimum-degree=0",
        "--modulus=5",
        "--class-cocycle",
        "0",
        "0",
        rows.arg(),
        "--circular",
        "--tolerance=1e-6",
    ];
    let out = run(&args);
    assert!(out.status.success(), "{}", stderr(&out));
    let bytes = std::fs::read(artifact.path()).unwrap();
    let mut limits = BipersistenceProofLimits::default();
    let error = verify_bipersistence(&bytes, limits).unwrap_err();
    assert!(
        error
            .to_string()
            .contains("bipersistence circular tolerance exceeds its limit"),
        "{error}"
    );
    limits.circular.max_tolerance = 1e-6;
    let checked = verify_bipersistence(&bytes, limits).unwrap();
    assert_eq!(checked.modulus, 5);
    assert_eq!(checked.class_atlases, 1);
    assert_eq!(checked.circular_families, 1);
    assert_eq!(checked.circular_family_successes, 1);

    let mut padded = std::fs::read(rows.path()).unwrap();
    padded.resize(4097, b' ');
    std::fs::write(rows.path(), padded).unwrap();
    args.push("--max-artifact-bytes=4096");
    let rejected = run(&args);
    assert!(!rejected.status.success());
    assert!(stderr(&rejected).contains("circular cocycle has at least 4097 bytes"));
    assert_eq!(std::fs::read(artifact.path()).unwrap(), bytes);
}

fn saved_module(name: &str) -> TempFile {
    let graph = persistent::essential_graph(&format!("{name}.spr"));
    let region = TempFile::new(&format!("{name}.txt"), "0 0\n0 1\n1 0\n");
    let saved = TempFile::new(&format!("{name}.hbp"), "");
    let out = run(&[
        "bipersistence",
        graph.arg(),
        saved.arg(),
        "--format=sparse",
        "--modulus=5",
        "--scale=1",
        "--scale=2",
        "--minimum-degree=2",
        "--minimum-degree=0",
        "--rectangle",
        "0",
        "0",
        "1",
        "1",
        "--region",
        region.arg(),
        "--class",
        "0",
        "0",
        "0",
        "--circular",
    ]);
    assert!(out.status.success(), "{}", stderr(&out));
    saved
}

#[test]
fn reopen_keeps_saved_claims_and_uses_the_saved_modulus_for_cocycles() {
    let saved = saved_module("reopen_claims");
    let original = std::fs::read(saved.path()).unwrap();
    let twice = TempFile::new("reopen_twice.txt", "2 3 -3\n");
    let output = TempFile::new("reopened.hbp", "");
    let report = TempFile::new("reopened.json", "");
    let out = run(&[
        "bipersistence",
        "--reopen",
        saved.arg(),
        output.arg(),
        "--class-cocycle",
        "0",
        "0",
        twice.arg(),
        "--report",
        report.arg(),
    ]);
    assert!(out.status.success(), "{}", stderr(&out));
    assert_eq!(std::fs::read(saved.path()).unwrap(), original);
    let bytes = std::fs::read(output.path()).unwrap();
    let checked = verify_bipersistence(&bytes, BipersistenceProofLimits::default()).unwrap();
    assert_eq!(checked.modulus, 5);
    assert_eq!(checked.rectangles, 1);
    assert_eq!(checked.regions, 1);
    assert_eq!(checked.class_atlases, 2);
    assert_eq!(checked.circular_families, 1);
    assert_eq!(checked.circular_family_successes, 4);
    let report: Value = serde_json::from_slice(&std::fs::read(report.path()).unwrap()).unwrap();
    assert_eq!(report["scales"], json!([1, 2]));
    assert_eq!(report["minimum_degrees"], json!([2, 0]));
    assert_eq!(report["rectangles"][0]["rank"], 1);
    assert_eq!(
        report["regions"],
        json!([{"grades": [[0, 0], [0, 1], [1, 0]], "rank": 1}])
    );
    assert_eq!(report["class_atlases"][0]["class"], json!([[0, 1]]));
    assert_eq!(report["class_atlases"][1]["class"], json!([[0, 2]]));
    let family = &report["circular_families"][0];
    assert_eq!(family["class"], json!([[0, 1]]));
    assert_eq!(family["entries"][0]["phase"].as_array().unwrap().len(), 4);
}

#[test]
fn reopen_conflicts_with_preflight_and_graph_options() {
    let input = TempFile::new("reopen_options.hbp", "");
    let output = TempFile::new("reopen_options_output.hbp", "untouched");
    let out = run(&["bipersistence", "--reopen", input.arg(), "--preflight"]);
    assert_eq!(out.status.code(), Some(2), "{}", stderr(&out));
    for option in [
        "--format=sparse",
        "--vertex-count=4",
        "--threshold=2",
        "--scale=1",
        "--minimum-degree=0",
        "--modulus=47",
        "--threads=1",
    ] {
        let out = run(&[
            "bipersistence",
            "--reopen",
            input.arg(),
            output.arg(),
            option,
        ]);
        assert_eq!(out.status.code(), Some(2), "{option}: {}", stderr(&out));
    }
    assert_eq!(std::fs::read_to_string(output.path()).unwrap(), "untouched");
}

#[test]
fn reopen_rejects_overwriting_the_input_with_either_output() {
    let saved = saved_module("reopen_overwrite");
    let original = std::fs::read(saved.path()).unwrap();
    let other = TempFile::new("reopen_other", "untouched");
    for (output, report) in [(saved.arg(), other.arg()), (other.arg(), saved.arg())] {
        let out = run(&[
            "bipersistence",
            "--reopen",
            saved.arg(),
            output,
            "--report",
            report,
        ]);
        assert!(!out.status.success());
        assert!(
            stderr(&out).contains("would overwrite input"),
            "{}",
            stderr(&out)
        );
        assert_eq!(std::fs::read(saved.path()).unwrap(), original);
        assert_eq!(std::fs::read_to_string(other.path()).unwrap(), "untouched");
    }
}

#[test]
fn reopen_checks_input_and_output_bounds_before_writing() {
    let saved = saved_module("reopen_bounds");
    let bytes = std::fs::read(saved.path()).unwrap();
    let output = TempFile::new("reopen_bounds_copy.hbp", "");
    let report = TempFile::new("reopen_bounds.json", "");
    let reopen = |options: &[&str]| {
        let mut args = vec![
            "bipersistence",
            "--reopen",
            saved.arg(),
            output.arg(),
            "--report",
            report.arg(),
        ];
        args.extend_from_slice(options);
        run(&args)
    };
    let exact = format!("--max-artifact-bytes={}", bytes.len());
    let out = reopen(&[&exact]);
    assert!(out.status.success(), "{}", stderr(&out));
    let json = std::fs::read(report.path()).unwrap();
    assert_eq!(std::fs::read(output.path()).unwrap(), bytes);

    let check = |options: &[&str]| {
        let out = reopen(options);
        assert!(!out.status.success());
        assert_eq!(std::fs::read(output.path()).unwrap(), bytes);
        assert_eq!(std::fs::read(report.path()).unwrap(), json);
    };
    check(&["--max-nodes=3"]);
    check(&[&format!("--max-artifact-bytes={}", bytes.len() - 1)]);
    check(&[&exact, "--rectangle", "0", "0", "0", "1"]);
    let mut damaged = bytes.clone();
    *damaged.last_mut().unwrap() ^= 1;
    std::fs::write(saved.path(), damaged).unwrap();
    check(&[]);
}
