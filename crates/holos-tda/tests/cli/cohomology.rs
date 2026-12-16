use super::*;

#[test]
fn dimension_generic_cohomology_cli_relates_h2() {
    let graph = octahedral_sphere_file("cohomology_sphere.spr");
    let out = run(&[
        "cohomology",
        graph.path().to_str().unwrap(),
        graph.path().to_str().unwrap(),
        "--format",
        "sparse",
        "--at",
        "1",
        "--homology-dim",
        "2",
        "--modulus",
        "5",
    ]);
    assert!(out.status.success(), "stderr: {}", stderr(&out));
    let text = stdout(&out);
    assert!(text.contains("H2 at 1 over Z/5 has rank 1"), "{text}");
    assert!(text.contains("relation rank 1"), "{text}");
    assert!(text.contains("isomorphism true"), "{text}");
}

#[test]
fn cohomology_exports_a_ripser_oriented_cocycle_for_circular() {
    let graph = TempFile::new(
        "cohomology_export_cycle.spr",
        "0 1 1\n0 3 1\n1 2 1\n2 3 1\n",
    );
    let cocycle = TempFile::new("cohomology_export_cycle.cocycle", "previous output");
    let cohomology = run(&[
        "cohomology",
        graph.arg(),
        "--format",
        "sparse",
        "--at",
        "1",
        "--homology-dim",
        "1",
        "--modulus",
        "5",
        "--cocycle",
        cocycle.arg(),
        "--basis",
        "0",
    ]);
    assert!(
        cohomology.status.success(),
        "stderr: {}",
        stderr(&cohomology)
    );
    let summary = stdout(&cohomology);
    assert!(summary.contains("basis 0"), "{summary}");
    assert!(summary.contains("[2, 3]:1"), "{summary}");
    assert_eq!(std::fs::read_to_string(cocycle.path()).unwrap(), "3 2 4\n");

    let artifact = TempFile::new("cohomology_export_cycle.hcc", "");
    let circular = run(&[
        "circular",
        graph.arg(),
        cocycle.arg(),
        artifact.arg(),
        "--format",
        "sparse",
        "--at",
        "1",
        "--modulus",
        "5",
    ]);
    assert!(circular.status.success(), "stderr: {}", stderr(&circular));
    let bytes = std::fs::read(artifact.path()).unwrap();
    assert!(is_circular_coordinate(&bytes));
    let checked = verify_circular_coordinate(&bytes, CircularProofLimits::default()).unwrap();
    assert_eq!(checked.coordinates, 1);
}

#[test]
fn sparse_cohomology_and_circular_preserve_an_isolated_last_vertex() {
    let cycle = "0 1 1\n0 3 1\n1 2 1\n2 3 1\n";
    let isolated = TempFile::new("isolated.spr", cycle);
    let attached = TempFile::new("attached.spr", &format!("{cycle}0 4 1\n"));
    let run_pair = |mut args: Vec<&str>| {
        args.extend(["--format", "sparse", "--vertex-count", "5"]);
        args.extend(["--at", "1", "--modulus", "5"]);
        let out = run(&args);
        assert!(out.status.success(), "{}", stderr(&out));
        out
    };
    for (source, target) in [(&attached, &isolated), (&isolated, &attached)] {
        let cocycle = TempFile::new("isolated.cocycle", "");
        let artifact = TempFile::new("isolated.hcc", "");
        let phases = TempFile::new("isolated.phases", "");
        let relation = run_pair(vec![
            "cohomology",
            source.arg(),
            target.arg(),
            "--homology-dim",
            "1",
            "--cocycle",
            cocycle.arg(),
            "--basis",
            "0",
        ]);
        assert!(stdout(&relation).contains("isomorphism true"));
        run_pair(vec![
            "circular",
            source.arg(),
            cocycle.arg(),
            artifact.arg(),
            "--continue-to",
            target.arg(),
            "--continued-phases",
            phases.arg(),
        ]);
        let continued = std::fs::read_to_string(phases.path()).unwrap();
        assert_eq!(continued.lines().count(), 5);
        let bytes = std::fs::read(artifact.path()).unwrap();
        let checked = verify_circular_coordinate(&bytes, CircularProofLimits::default()).unwrap();
        assert_eq!(checked.edges, 9);
        assert_eq!(
            checked.continuation,
            Some(holos_tda_check::VerifiedCircularContinuationKind::Unique)
        );
    }
}

#[test]
fn cohomology_rejects_invalid_cocycle_selections_before_writing() {
    let graph = TempFile::new(
        "cohomology_export_invalid.spr",
        "0 1 1\n0 3 1\n1 2 1\n2 3 1\n",
    );
    let cocycle = TempFile::new("cohomology_export_invalid.cocycle", "previous output");
    let output = cocycle.arg();
    let dim = run(&[
        "cohomology",
        graph.arg(),
        "--format",
        "sparse",
        "--at",
        "1",
        "--homology-dim",
        "0",
        "--cocycle",
        output,
        "--basis",
        "0",
    ]);
    assert!(!dim.status.success());
    assert!(stderr(&dim).contains("--cocycle requires --homology-dim 1"));
    assert_eq!(
        std::fs::read_to_string(cocycle.path()).unwrap(),
        "previous output"
    );

    let range = run(&[
        "cohomology",
        graph.arg(),
        "--format",
        "sparse",
        "--at",
        "1",
        "--homology-dim",
        "1",
        "--modulus",
        "5",
        "--cocycle",
        output,
        "--basis",
        "1",
    ]);
    assert!(!range.status.success());
    assert!(stderr(&range).contains("--basis 1 is out of range"));
    assert_eq!(
        std::fs::read_to_string(cocycle.path()).unwrap(),
        "previous output"
    );
}

#[test]
fn cohomology_cocycle_output_cannot_replace_either_graph() {
    let input = TempFile::new(
        "cohomology_export_collision_input.spr",
        "0 1 1\n0 3 1\n1 2 1\n2 3 1\n",
    );
    let other = TempFile::new(
        "cohomology_export_collision_other.spr",
        "0 1 1\n0 3 1\n1 2 1\n2 3 1\n",
    );
    let run_export = |output: &str| {
        let mut args = vec![
            "cohomology",
            input.arg(),
            other.arg(),
            "--format",
            "sparse",
            "--at",
            "1",
            "--homology-dim",
            "1",
            "--cocycle",
            output,
            "--basis",
            "0",
        ];
        args.extend(["--modulus", "5"]);
        run(&args)
    };

    let input_contents = std::fs::read_to_string(input.path()).unwrap();
    let input_collision = run_export(input.arg());
    assert!(!input_collision.status.success());
    assert!(stderr(&input_collision).contains("would overwrite input"));
    assert_eq!(
        std::fs::read_to_string(input.path()).unwrap(),
        input_contents
    );

    let other_contents = std::fs::read_to_string(other.path()).unwrap();
    let other_collision = run_export(other.arg());
    assert!(!other_collision.status.success());
    assert!(stderr(&other_collision).contains("would overwrite input"));
    assert_eq!(
        std::fs::read_to_string(other.path()).unwrap(),
        other_contents
    );
}

#[test]
fn cohomology_cocycle_export_requires_both_options() {
    let graph = TempFile::new("cohomology_export_pair.spr", "0 1 1\n0 3 1\n1 2 1\n2 3 1\n");
    let output = TempFile::new("cohomology_export_pair.cocycle", "");
    let base = [
        "cohomology",
        graph.arg(),
        "--format",
        "sparse",
        "--at",
        "1",
        "--homology-dim",
        "1",
    ];

    let mut cocycle_args = base.to_vec();
    cocycle_args.extend(["--cocycle", output.arg()]);
    let cocycle_only = run(&cocycle_args);
    assert!(!cocycle_only.status.success());
    assert!(stderr(&cocycle_only).contains("--basis"));

    let mut basis_args = base.to_vec();
    basis_args.extend(["--basis", "0"]);
    let basis_only = run(&basis_args);
    assert!(!basis_only.status.success());
    assert!(stderr(&basis_only).contains("--cocycle"));
}
