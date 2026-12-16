use super::*;

#[test]
fn bipersistence_cli_writes_a_checked_class_aware_module() {
    let input = TempFile::new(
        "bipersistence.sparse",
        "0 1 1\n1 2 1\n2 3 1\n0 3 1\n0 2 2\n1 3 2\n",
    );
    let artifact = TempFile::new_bytes("bipersistence.hbp", b"");
    let report = TempFile::new_bytes("bipersistence.json", b"");
    let out = run(&[
        "bipersistence",
        input.path().to_str().unwrap(),
        artifact.path().to_str().unwrap(),
        "--format",
        "sparse",
        "--rectangle",
        "1",
        "1",
        "2",
        "3",
        "--class",
        "1",
        "1",
        "0",
        "--circular",
        "--report",
        report.path().to_str().unwrap(),
    ]);
    assert!(out.status.success(), "stderr: {}", stderr(&out));
    let bytes = std::fs::read(artifact.path()).unwrap();
    assert!(is_bipersistence(&bytes));
    let checked = verify_bipersistence(&bytes, BipersistenceProofLimits::default()).unwrap();
    assert_eq!(checked.nodes, 12);
    assert_eq!(checked.rectangles, 1);
    assert_eq!(checked.class_atlases, 1);
    assert_eq!(checked.circular_families, 1);
    let report = std::fs::read_to_string(report.path()).unwrap();
    assert!(report.contains("\"format\": \"holos-degree-rips-report-v1\""));
    assert!(report.contains("\"rectangles\":"));
    assert!(report.contains("\"kind\":\"no_extension\""));
}

#[test]
fn bipersistence_circular_tolerance_uses_the_checker_override() {
    let input = TempFile::new(
        "bipersistence_tolerance.sparse",
        "0 1 1\n1 2 1\n2 3 1\n0 3 1\n0 2 2\n1 3 2\n",
    );
    let artifact = TempFile::new_bytes("bipersistence_tolerance.hbp", b"");
    let out = run(&[
        "bipersistence",
        input.path().to_str().unwrap(),
        artifact.path().to_str().unwrap(),
        "--format",
        "sparse",
        "--class",
        "1",
        "1",
        "0",
        "--circular",
        "--tolerance",
        "1e-6",
    ]);
    assert!(out.status.success(), "stderr: {}", stderr(&out));

    let bytes = std::fs::read(artifact.path()).unwrap();
    let error = verify_bipersistence(&bytes, BipersistenceProofLimits::default()).unwrap_err();
    assert!(
        error
            .to_string()
            .contains("bipersistence circular tolerance exceeds its limit")
    );

    let mut limits = BipersistenceProofLimits::default();
    limits.circular.max_tolerance = 1e-6;
    let checked = verify_bipersistence(&bytes, limits).unwrap();
    assert_eq!(checked.circular_families, 1);
}

#[test]
fn bipersistence_cli_accepts_a_cocycle_class() {
    let input = TempFile::new(
        "bipersistence_cocycle.sparse",
        "0 1 1\n1 2 1\n2 3 1\n0 3 1\n",
    );
    let cocycle = TempFile::new("bipersistence_cocycle.txt", "0 1 1\n");
    let artifact = TempFile::new_bytes("bipersistence_cocycle.hbp", b"");
    let out = run(&[
        "bipersistence",
        input.path().to_str().unwrap(),
        artifact.path().to_str().unwrap(),
        "--format",
        "sparse",
        "--class-cocycle",
        "1",
        "1",
        cocycle.path().to_str().unwrap(),
        "--circular",
    ]);
    assert!(out.status.success(), "stderr: {}", stderr(&out));
    let bytes = std::fs::read(artifact.path()).unwrap();
    let checked = verify_bipersistence(&bytes, BipersistenceProofLimits::default()).unwrap();
    assert_eq!(checked.class_atlases, 1);
    assert_eq!(checked.circular_families, 1);
}

#[test]
fn bipersistence_cli_checks_a_declared_finite_grid() {
    let input = TempFile::new(
        "bipersistence_grid.sparse",
        "0 1 1\n1 2 1\n2 3 1\n0 3 1\n0 2 2\n1 3 2\n",
    );
    let artifact = TempFile::new_bytes("bipersistence_grid.hbp", b"");
    let region = TempFile::new("bipersistence_region.txt", "0 1\n1 0\n1 1\n");
    let out = run(&[
        "bipersistence",
        input.path().to_str().unwrap(),
        artifact.path().to_str().unwrap(),
        "--format",
        "sparse",
        "--scale",
        "1",
        "--region",
        region.path().to_str().unwrap(),
        "--scale",
        "2",
        "--minimum-degree",
        "2",
        "--minimum-degree",
        "0",
        "--rectangle",
        "0",
        "0",
        "1",
        "1",
    ]);
    assert!(out.status.success(), "stderr: {}", stderr(&out));
    let bytes = std::fs::read(artifact.path()).unwrap();
    let checked = verify_bipersistence(&bytes, BipersistenceProofLimits::default()).unwrap();
    assert_eq!(checked.scales, 2);
    assert_eq!(checked.density_levels, 2);
    assert_eq!(checked.nodes, 4);
    assert_eq!(checked.rectangles, 1);
    assert_eq!(checked.regions, 1);
}

#[test]
fn point_cloud_end_to_end() {
    // Unit square: sides 1, diagonals sqrt(2). The default threshold is the
    // enclosing radius, so H1 is the finite bar (1, sqrt(2)).
    let f = TempFile::new("square.csv", "0 0\n1 0\n1 1\n0 1\n");
    let out = run(&[f.path().to_str().unwrap(), "--dim", "1"]);
    assert!(out.status.success(), "stderr: {}", stderr(&out));
    let text = stdout(&out);
    assert!(text.contains("persistence intervals in dim 0:"), "{text}");
    assert!(text.contains("persistence intervals in dim 1:"), "{text}");
    assert_eq!(text.matches(" [0,1)").count(), 3, "{text}");
    assert_eq!(text.matches(" [0, )").count(), 1, "{text}");
    assert!(text.contains(" [1,1.4142135623730951)"), "{text}");
}

#[test]
fn sparse_vertex_count_includes_trailing_isolates() {
    let input = TempFile::new("square_isolates.sparse", "0 1 1\n1 2 1\n2 3 1\n0 3 1\n");
    let out = run(&[input.arg(), "--format", "sparse", "--vertex-count", "6"]);
    assert!(out.status.success(), "{}", stderr(&out));
    let text = stdout(&out);
    assert_eq!(
        dim_section(&text, 0),
        " [0,1)\n [0,1)\n [0,1)\n [0, )\n [0, )\n [0, )\n"
    );
    assert_eq!(dim_section(&text, 1), " [1, )\n");
}

#[test]
fn empty_sparse_file_keeps_all_declared_vertices() {
    let input = TempFile::new("isolates.sparse", "");
    let out = run(&[input.arg(), "--format", "sparse", "--vertex-count", "3"]);
    assert!(out.status.success(), "{}", stderr(&out));
    assert_eq!(dim_section(&stdout(&out), 0), " [0, )\n [0, )\n [0, )\n");
}

#[test]
fn sparse_vertex_count_rejects_out_of_range_endpoints() {
    for edge in ["0 3 1\n", "4 1 1\n"] {
        let input = TempFile::new("invalid_endpoint.sparse", edge);
        let out = run(&[input.arg(), "--format", "sparse", "--vertex-count", "3"]);
        assert!(!out.status.success(), "accepted edge {edge}");
        assert!(
            stderr(&out).contains("requires at least"),
            "{}",
            stderr(&out)
        );
    }
}

#[test]
fn vertex_count_requires_sparse_format() {
    let input = TempFile::new("vertex_count.csv", "0 1 1\n1 2 1\n");
    for out in [
        run(&[input.arg(), "--vertex-count", "4"]),
        run(&[input.arg(), "--format=lower-distance", "--vertex-count=4"]),
        run(&[
            "verify-collapse",
            input.arg(),
            "missing.hcol",
            "--vertex-count=4",
        ]),
    ] {
        assert!(!out.status.success());
        assert!(
            stderr(&out).contains("--vertex-count requires --format sparse"),
            "{}",
            stderr(&out)
        );
    }
}

#[test]
fn sparse_vertex_count_checks_the_workflow_limit_before_reading() {
    let out = run(&[
        "cohomology",
        "missing.spr",
        "--at=1",
        "--homology-dim=1",
        "--format=sparse",
        "--vertex-count=1000001",
    ]);
    assert!(!out.status.success());
    assert!(
        stderr(&out).contains("--vertex-count 1000001 exceeds"),
        "{}",
        stderr(&out)
    );
}

#[test]
fn sparse_proofs_bound_inferred_vertex_counts() {
    let input = TempFile::new("large_label.spr", "0 1000000 1\n");
    let output = TempFile::new("large_label.hpc", "previous artifact");
    for out in [
        run(&[
            "cohomology",
            input.arg(),
            "--at=1",
            "--homology-dim=1",
            "--format=sparse",
        ]),
        run(&[
            "persistent-class",
            input.arg(),
            output.arg(),
            "--format=sparse",
            "--space=0",
            "--basis=0",
        ]),
    ] {
        assert!(!out.status.success());
        assert!(
            stderr(&out).contains("inferred vertex count 1000001 exceeds the limit of 1000000"),
            "{}",
            stderr(&out)
        );
    }
    assert_eq!(
        std::fs::read_to_string(output.arg()).unwrap(),
        "previous artifact"
    );
}

#[test]
fn csv_distinguishes_a_cutoff_from_the_finite_death() {
    let input = TempFile::new("cutoff.csv", "# x,y\n0,0\n1,0\n1,1\n0,1\n");
    let truncated = run(&[input.arg(), "--threshold", "1", "--output", "csv"]);
    assert!(truncated.status.success(), "{}", stderr(&truncated));
    assert_eq!(
        stdout(&truncated),
        "dim,birth,death\n0,0,1\n0,0,1\n0,0,1\n0,0,inf\n1,1,inf\n"
    );

    let full = run(&[input.arg(), "--output", "csv"]);
    assert!(full.status.success(), "{}", stderr(&full));
    let table = stdout(&full);
    let death = table.lines().last().unwrap().strip_prefix("1,1,").unwrap();
    assert_eq!(death.parse::<f64>().unwrap(), 2.0_f64.sqrt());
}

#[test]
fn finite_point_threshold_uses_native_graph_construction() {
    let f = TempFile::new("native_square.csv", "0 0\n1 0\n1 1\n0 1\n");
    let out = run(&[
        f.path().to_str().unwrap(),
        "--dim",
        "1",
        "--threshold",
        "1.1",
        "--threads",
        "3",
    ]);
    assert!(out.status.success(), "stderr: {}", stderr(&out));
    assert!(stderr(&out).contains("4 edges"), "{}", stderr(&out));
    assert!(
        stderr(&out).contains("KdTree point construction"),
        "{}",
        stderr(&out)
    );
    assert!(stdout(&out).contains(" [1, )"), "{}", stdout(&out));
}

#[test]
fn lower_distance_end_to_end_with_empty_top_dimension() {
    // Unit triangle: H1 and H2 are both empty. Their headers must still
    // print, in ripser-compatible syntax.
    let f = TempFile::new("triangle.lower", "1\n1 1\n");
    let out = run(&[f.path().to_str().unwrap(), "--dim", "2"]);
    assert!(out.status.success(), "stderr: {}", stderr(&out));
    assert_eq!(
        stdout(&out),
        "persistence intervals in dim 0:\n [0,1)\n [0,1)\n [0, )\n\
         persistence intervals in dim 1:\npersistence intervals in dim 2:\n"
    );
}

#[test]
fn modulus_decides_projective_plane_torsion() {
    // Ripser's 13-vertex RP^2 triangulation: H1 and H2 exist over Z/2 only.
    let fixture = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/data/projective_plane.lower_distance_matrix"
    );
    let out = run(&[fixture, "--dim", "2", "--modulus", "2"]);
    assert!(out.status.success(), "stderr: {}", stderr(&out));
    let text = stdout(&out);
    assert_eq!(dim_section(&text, 1), " [1,2)\n", "{text}");
    assert_eq!(dim_section(&text, 2), " [1,2)\n", "{text}");

    let out = run(&[fixture, "--dim", "2", "--modulus", "3"]);
    assert!(out.status.success(), "stderr: {}", stderr(&out));
    let text = stdout(&out);
    assert_eq!(dim_section(&text, 1), "", "{text}");
    assert_eq!(dim_section(&text, 2), "", "{text}");
}

#[test]
fn max_vertices_cli_reports_capacity_without_an_input() {
    let out = run(&["max-vertices", "--dim", "2", "--modulus", "2"]);
    assert!(out.status.success(), "stderr: {}", stderr(&out));
    assert_eq!(stdout(&out).trim(), "145056");
    let default = run(&["max-vertices"]);
    assert!(default.status.success());
    assert_eq!(
        stdout(&default).trim(),
        holos_tda::max_vertices(1, 2).unwrap().to_string()
    );
    let help = run(&["max-vertices", "--help"]);
    assert!(stdout(&help).contains("memory or running time"));
}

#[test]
fn max_vertices_cli_reports_invalid_parameters() {
    let invalid_modulus = run(&["max-vertices", "--dim", "1", "--modulus", "4"]);
    assert!(!invalid_modulus.status.success());
    assert!(stderr(&invalid_modulus).contains("modulus must be a prime below 32768"));

    let dim = usize::MAX.to_string();
    let invalid_dimension = run(&["max-vertices", "--dim", dim.as_str(), "--modulus", "2"]);
    assert!(!invalid_dimension.status.success());
    assert!(
        stderr(&invalid_dimension).contains("max_dim"),
        "{}",
        stderr(&invalid_dimension)
    );
}

#[test]
fn help_warns_about_dense_storage_and_persistent_source_edges() {
    let dense = run(&["--help"]);
    assert!(dense.status.success());
    let help = stdout(&dense)
        .split_whitespace()
        .collect::<Vec<_>>()
        .join(" ");
    assert!(help.contains("max-vertices"), "{help}");
    assert!(help.contains("Square adds a full matrix"), "{help}");
    assert!(
        help.contains("bypasses the automatic memory budget"),
        "{help}"
    );

    let persistent = run(&["persistent-class", "--help"]);
    assert!(persistent.status.success());
    assert!(
        stdout(&persistent)
            .split_whitespace()
            .collect::<Vec<_>>()
            .join(" ")
            .contains("binds every finite source edge"),
        "{}",
        stdout(&persistent)
    );
}

#[test]
fn finite_point_threshold_preserves_h0_bars_and_edge_count() {
    // The 40-point clique exceeds the sparse edge limit. The two groups
    // of duplicates join at the threshold in a later forest round.
    let points = "0 0\n1 0\n".repeat(20) + "3 0\n5 2\n";
    let input = TempFile::new("h0_threshold.csv", &points);
    let auto = run(&[input.arg(), "--dim=0", "--threshold=1"]);
    let graph = run(&[input.arg(), "--dim=0", "--threshold=1", "--engine=sparse"]);
    assert!(auto.status.success(), "{}", stderr(&auto));
    assert!(graph.status.success(), "{}", stderr(&graph));
    assert_eq!(stderr(&auto), stderr(&graph));
    assert_eq!(stdout(&auto), stdout(&graph));
    assert_eq!(
        stderr(&auto),
        "42 points, 780 edges, threshold 1, KdTree point construction\n"
    );
    assert_eq!(
        stdout(&auto),
        "persistence intervals in dim 0:\n [0,1)\n [0, )\n [0, )\n [0, )\n"
    );
}

#[test]
fn axis_line_reports_every_pair_at_the_threshold() {
    // At x = 2^53, x + 3 rounds to x + 4. The gap to x + 4 still exceeds 3.
    let input = TempFile::new(
        "axis.csv",
        "0 9007199254740996\n0 9007199254740992\n0 9007199254740994\n0 9007199254740992\n",
    );
    for (threshold, edges) in [("-0", 1), ("3", 4), ("4", 6)] {
        let out = run(&[input.arg(), "--dim=2", &format!("--threshold={threshold}")]);
        assert!(out.status.success(), "{}", stderr(&out));
        let report = format!("4 points, {edges} edges, threshold {threshold}");
        assert!(stderr(&out).contains(&report), "{}", stderr(&out));
        assert_eq!(dim_section(&stdout(&out), 2), "");
    }
}

#[test]
fn point_shortcuts_keep_the_same_threshold_and_components() {
    for (data, args) in [
        ("-1 2\n0 2\n5 2\n1 2\n", "--dim=2"),
        ("3 4\n2 0\n0 0\n3 4\n2 -0\n2 0\n", "--threshold=-0"),
        ("1e308\n-1e308\n0\n0\n", "--threshold=inf"),
    ] {
        let input = TempFile::new("points.csv", data);
        let reference = run(&[input.arg(), args, "--engine=sparse"]);
        assert!(reference.status.success(), "{}", stderr(&reference));
        for budget in ["--threads=1", "--threads=4"] {
            let simple = run(&[input.arg(), args, budget]);
            assert!(simple.status.success(), "{}", stderr(&simple));
            assert_eq!(stdout(&simple), stdout(&reference));
            assert_eq!(stderr(&simple), stderr(&reference));
        }
    }
}

#[test]
fn point_reports_precede_field_errors_only_after_construction() {
    let input = TempFile::new("invalid-field.csv", "0\n1\n");
    for (dim, threshold, report) in [
        ("0", None, "holos:"),
        ("1", None, "2 points, threshold 1 (enclosing radius)"),
        ("0", Some("1"), "2 points, 1 edges, threshold 1"),
        ("1", Some("1"), "2 points, 1 edges, threshold 1"),
    ] {
        let mut args = vec![input.arg(), "--dim", dim, "--modulus=4"];
        if let Some(t) = threshold {
            args.extend(["--threshold", t]);
        }
        let output = run(&args);
        assert!(!output.status.success());
        let message = stderr(&output);
        assert!(message.starts_with(report), "{message}");
        assert!(message.contains("modulus must be a prime"), "{message}");
    }
}
