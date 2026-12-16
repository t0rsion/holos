use std::fmt::Write as _;

use super::*;

const ESSENTIAL_GRAPH: &str = "0 1 1\n0 3 1\n1 2 1\n2 3 1\n";
const FINITE_GRAPH: &str = "0 1 1\n0 2 2\n0 3 1\n1 2 1\n1 3 2\n2 3 1\n";
const DECIMAL_GRAPH: &str = "0 1 0.1\n1 2 0.2\n2 3 0.3\n0 3 0.4\n0 2 0.8\n1 3 0.9\n";
const LOWER_DISTANCE_BASE: &str = "1 2 1 1 2 1\n";
const LOWER_DISTANCE_CHANGED: &str = "1 2 1 1 2.5 1\n";

pub(super) fn essential_graph(name: &str) -> TempFile {
    TempFile::new(name, ESSENTIAL_GRAPH)
}

fn finite_graph(name: &str) -> TempFile {
    TempFile::new(name, FINITE_GRAPH)
}

fn decimal_graph(name: &str) -> TempFile {
    TempFile::new(name, DECIMAL_GRAPH)
}

fn selected_workflow_args<'a>(
    workflow: &'static str,
    input: &'a TempFile,
    output: &'a TempFile,
    format: &'static str,
    threshold: &'static str,
    modulus: &'static str,
) -> Vec<&'a str> {
    vec![
        workflow,
        input.arg(),
        output.arg(),
        "--format",
        format,
        "--threshold",
        threshold,
        "--modulus",
        modulus,
        "--space",
        "0",
        "--basis",
        "0",
    ]
}

fn produce_representatives(
    graph: &TempFile,
    classes: &TempFile,
    threshold: &'static str,
    modulus: &'static str,
) -> std::process::Output {
    run(&[
        graph.arg(),
        "--format",
        "sparse",
        "--threshold",
        threshold,
        "--modulus",
        modulus,
        "--representatives",
        classes.arg(),
    ])
}

fn listing_fixture(name: &str) -> (TempFile, TempFile, serde_json::Value) {
    let graph = TempFile::new(
        &format!("{name}.spr"),
        &format!("{FINITE_GRAPH}4 5 1\n4 7 1\n5 6 1\n6 7 1\n8 9 1\n8 11 1\n9 10 1\n10 11 1\n"),
    );
    let classes = TempFile::new(&format!("{name}.json"), "");
    let computed = produce_representatives(&graph, &classes, "2", "47");
    assert!(computed.status.success(), "{}", stderr(&computed));
    let document = serde_json::from_slice(&std::fs::read(classes.path()).unwrap()).unwrap();
    (graph, classes, document)
}

#[test]
fn list_classes_prints_selectors_in_file_order_for_tied_classes() {
    let (graph, classes, document) = listing_fixture("list_tied");
    let listed = run(&["list-classes", classes.arg()]);
    assert!(listed.status.success(), "{}", stderr(&listed));
    let text = stdout(&listed);
    let spaces = &document["spaces"];
    let id = |space: usize, basis: usize| spaces[space]["basis"][basis]["id"].as_str().unwrap();
    assert_eq!(
        text,
        format!(
            "--space 0 --basis 0  interval [1, 2)  Z/47  scale {}  class ID {}\n\
             --space 1 --basis 0  interval [1, infinity)  Z/47  scale 2  class ID {}\n\
             --space 1 --basis 1  interval [1, infinity)  Z/47  scale 2  class ID {}\n",
            spaces[0]["basis"][0]["scale"],
            id(0, 0),
            id(1, 0),
            id(1, 1)
        )
    );

    let artifact = TempFile::new("list_tied.hspc", "");
    let mut args = vec![
        "persistent-class",
        graph.arg(),
        artifact.arg(),
        "--format",
        "sparse",
        "--threshold",
        "2",
        "--class-spaces",
        classes.arg(),
    ];
    let row = text.lines().next_back().unwrap();
    args.extend(row.split_whitespace().take(4));
    let output = run(&args);
    assert!(output.status.success(), "{}", stderr(&output));
    let bytes = std::fs::read(artifact.path()).unwrap();
    let checked = verify_persistent_class(&bytes, ProofLimits::default()).unwrap();
    assert_eq!(checked.space_index(), 1);
    assert_eq!(checked.basis_index(), 1);
    let mut checked_id = String::new();
    for byte in checked.class_id() {
        write!(checked_id, "{byte:02x}").unwrap();
    }
    assert_eq!(checked_id, id(1, 1));
}

#[test]
fn list_classes_rejects_a_bad_last_class_before_printing() {
    let (_, classes, document) = listing_fixture("list_invalid");
    let other = &document["spaces"][1]["basis"][0];
    for (field, value, diagnostic) in [
        ("/index", 0.into(), "index"),
        ("/provenance", serde_json::Value::Null, "provenance"),
        ("/id", other["id"].clone(), "identity"),
        ("/provenance/class_digest", other["id"].clone(), "identity"),
        ("/terms", other["terms"].clone(), "identifier"),
        ("/provenance/birth", 0.into(), "provenance"),
        ("/provenance/interval/0", 2.into(), "interval"),
        ("/provenance/modulus", 5.into(), "field"),
        ("/provenance/scale", 1.into(), "scale"),
    ] {
        let mut bad = document.clone();
        *bad["spaces"][1]["basis"][1].pointer_mut(field).unwrap() = value;
        std::fs::write(classes.path(), bad.to_string()).unwrap();
        let output = run(&["list-classes", classes.arg()]);
        assert!(!output.status.success(), "accepted changed {field}");
        assert!(output.stdout.is_empty());
        assert!(stderr(&output).contains(diagnostic), "{}", stderr(&output));
    }
}

#[test]
fn list_classes_reports_empty_spaces_and_enforces_the_byte_limit() {
    let graph = essential_graph("list_empty.spr");
    let classes = TempFile::new("list_empty.json", "");
    let computed = produce_representatives(&graph, &classes, "0.5", "47");
    assert!(computed.status.success(), "{}", stderr(&computed));
    let output = run(&["list-classes", classes.arg()]);
    assert!(output.status.success(), "{}", stderr(&output));
    assert!(output.stdout.is_empty());
    assert!(stderr(&output).contains("No persistent H1 classes"));

    let capped = run(&["list-classes", classes.arg(), "--max-artifact-bytes", "1"]);
    assert!(!capped.status.success());
    assert!(capped.stdout.is_empty());
    assert!(stderr(&capped).contains("above the limit"));
}

#[test]
fn persistent_class_cli_hands_a_finite_witness_to_the_checker() {
    let graph = finite_graph("persistent_class_finite.spr");
    let artifact = TempFile::new("persistent_class_finite.hspc", "");
    let output = run(&selected_workflow_args(
        "persistent-class",
        &graph,
        &artifact,
        "sparse",
        "2",
        "5",
    ));
    assert!(output.status.success(), "stderr: {}", stderr(&output));
    let bytes = std::fs::read(artifact.path()).unwrap();
    assert!(is_persistent_class(&bytes));
    let checked = verify_persistent_class(&bytes, ProofLimits::default()).unwrap();
    assert_eq!(checked.interval().birth, 1.0);
    assert_eq!(checked.interval().death, 2.0);
    assert!(!checked.cycle().is_empty());
    assert!(!checked.bounding_chain().is_empty());
}

#[test]
fn persistent_class_cli_hands_an_essential_witness_to_the_checker() {
    let graph = essential_graph("persistent_class_essential.spr");
    let artifact = TempFile::new("persistent_class_essential.hspc", "");
    let output = run(&selected_workflow_args(
        "persistent-class",
        &graph,
        &artifact,
        "sparse",
        "1",
        "5",
    ));
    assert!(output.status.success(), "stderr: {}", stderr(&output));
    let bytes = std::fs::read(artifact.path()).unwrap();
    assert!(is_persistent_class(&bytes));
    let checked = verify_persistent_class(&bytes, ProofLimits::default()).unwrap();
    assert!(checked.interval().death.is_infinite());
    assert!(checked.bounding_chain().is_empty());
}

#[test]
fn persistent_class_cli_matches_a_selected_representative_record() {
    let graph = decimal_graph("persistent_class_representative.spr");
    let classes = TempFile::new("persistent_class_representative.json", "");
    let computed = produce_representatives(&graph, &classes, "0.9", "5");
    assert!(computed.status.success(), "stderr: {}", stderr(&computed));

    let artifact = TempFile::new("persistent_class_representative.hspc", "");
    let mut args = vec![
        "persistent-class",
        graph.arg(),
        artifact.arg(),
        "--format",
        "sparse",
        "--threshold",
        "0.9",
        "--space",
        "0",
        "--basis",
        "0",
        "--class-spaces",
        classes.arg(),
    ];
    let output = run(&args);
    assert!(output.status.success(), "stderr: {}", stderr(&output));

    let original = std::fs::read(artifact.path()).unwrap();
    args.extend(["--modulus", "7"]);
    let mismatch = run(&args);
    assert!(!mismatch.status.success());
    assert!(stderr(&mismatch).contains("selected class uses modulus 5"));
    assert_eq!(std::fs::read(artifact.path()).unwrap(), original);
    let checked = verify_persistent_class(
        &std::fs::read(artifact.path()).unwrap(),
        ProofLimits::default(),
    )
    .unwrap();
    assert_eq!(checked.modulus(), 5);
    assert_eq!(checked.interval().birth, 0.4);
    assert_eq!(checked.interval().death, 0.8);
    assert!(checked.source().iter().any(|edge| edge.value() == 0.1));
}

#[test]
fn selected_classes_bind_trailing_isolated_vertices() {
    let graph = essential_graph("selected_isolates.spr");
    let classes = TempFile::new("selected_isolates.json", "");
    let produced = run(&[
        graph.arg(),
        "--format",
        "sparse",
        "--vertex-count",
        "6",
        "--threshold=1",
        "--modulus=5",
        "--representatives",
        classes.arg(),
    ]);
    assert!(produced.status.success(), "{}", stderr(&produced));
    let h0 = dim_section(&stdout(&produced), 0);
    assert_eq!(h0.matches("[0, )").count(), 3);

    let artifact = TempFile::new("selected_isolates.bin", "");
    let select = |workflow| {
        let mut args = selected_workflow_args(workflow, &graph, &artifact, "sparse", "1", "5");
        args.extend(["--class-spaces", classes.arg()]);
        let rejected = run(&args);
        assert!(!rejected.status.success());
        assert!(stderr(&rejected).contains("different active graph"));

        args.extend(["--vertex-count", "6"]);
        let out = run(&args);
        assert!(out.status.success(), "{}", stderr(&out));
        std::fs::read(artifact.path()).unwrap()
    };
    let bytes = select("persistent-class");
    let class = verify_persistent_class(&bytes, ProofLimits::default()).unwrap();
    assert_eq!(class.vertex_count(), 6);
    assert_eq!(class.source().len(), 4);
    let bytes = select("persistent-circular");
    let coordinate = verify_persistent_coordinate(&bytes, CircularProofLimits::default()).unwrap();
    assert_eq!(coordinate.class(), &class);
    assert_eq!(&coordinate.potential()[4..], &[0.0, 0.0]);

    let phases = TempFile::new("selected_isolates.phases", "");
    let mut args = vec![
        "circular",
        graph.arg(),
        classes.arg(),
        artifact.arg(),
        "--class",
        "0",
        "0",
        "--format=sparse",
        "--phases",
        phases.arg(),
    ];
    let rejected = run(&args);
    assert!(!rejected.status.success());
    assert!(
        stderr(&rejected).contains("different active graph"),
        "{}",
        stderr(&rejected)
    );
    args.push("--vertex-count=6");
    let out = run(&args);
    assert!(out.status.success(), "{}", stderr(&out));
    let bytes = std::fs::read(artifact.path()).unwrap();
    verify_circular_coordinate(&bytes, CircularProofLimits::default()).unwrap();
    assert_eq!(
        std::fs::read_to_string(phases.path())
            .unwrap()
            .lines()
            .count(),
        6
    );
}

#[test]
fn persistent_class_cli_rejects_a_representative_from_another_active_graph() {
    let graph = decimal_graph("persistent_class_representative_source.spr");
    let changed = TempFile::new(
        "persistent_class_representative_changed.spr",
        &DECIMAL_GRAPH.replace("0 1 0.1", "0 1 0.11"),
    );
    let classes = TempFile::new("persistent_class_representative_source.json", "");
    let computed = produce_representatives(&graph, &classes, "0.9", "5");
    assert!(computed.status.success(), "stderr: {}", stderr(&computed));

    let artifact = TempFile::new("persistent_class_representative_rejected.hspc", "previous");
    let mut args = selected_workflow_args(
        "persistent-class",
        &changed,
        &artifact,
        "sparse",
        "0.9",
        "5",
    );
    args.extend(["--class-spaces", classes.arg()]);
    let output = run(&args);
    assert!(!output.status.success());
    assert!(stderr(&output).contains("different active graph"));
    assert_eq!(
        std::fs::read_to_string(artifact.path()).unwrap(),
        "previous"
    );
}

#[test]
fn persistent_class_cli_keeps_all_lower_distance_edges_in_the_source_binding() {
    let base = TempFile::new("persistent_lower_base.lower", LOWER_DISTANCE_BASE);
    let changed = TempFile::new("persistent_lower_changed.lower", LOWER_DISTANCE_CHANGED);
    let base_artifact = TempFile::new("persistent_lower_base.hspc", "");
    let changed_artifact = TempFile::new("persistent_lower_changed.hspc", "");
    for (input, output) in [(&base, &base_artifact), (&changed, &changed_artifact)] {
        let result = run(&selected_workflow_args(
            "persistent-class",
            input,
            output,
            "lower-distance",
            "1",
            "5",
        ));
        assert!(result.status.success(), "stderr: {}", stderr(&result));
    }
    let base_bytes = std::fs::read(base_artifact.path()).unwrap();
    let changed_bytes = std::fs::read(changed_artifact.path()).unwrap();
    assert_ne!(base_bytes, changed_bytes);
    let base_checked = verify_persistent_class(&base_bytes, ProofLimits::default()).unwrap();
    let changed_checked = verify_persistent_class(&changed_bytes, ProofLimits::default()).unwrap();
    assert_eq!(base_checked.interval(), changed_checked.interval());
    assert_eq!(base_checked.source().len(), 6);
    assert_eq!(changed_checked.source().len(), 6);
    assert_eq!(base_checked.source()[4].value(), 2.0);
    assert_eq!(changed_checked.source()[4].value(), 2.5);
}

#[test]
fn persistent_lower_selection_keeps_isolates_and_the_largest_finite_edge() {
    // The final edge falls beyond the reader's 512-pair sample.
    let absent = "inf ".repeat(34 * 33 / 2 - 7);
    let text = format!("1 2 1 1 inf 1\n{absent}{:e}", f64::MAX);
    let graph = TempFile::new("persistent_isolates.lower", &text);
    let classes = TempFile::new("persistent_isolates.json", "");
    let artifact = TempFile::new("persistent_isolates.hspc", "");
    let produced = run(&[
        graph.arg(),
        "--modulus=47",
        "--representatives",
        classes.arg(),
    ]);
    assert!(produced.status.success(), "{}", stderr(&produced));

    let select = |option: &str, value: &str| {
        let result = run(&[
            "persistent-class",
            graph.arg(),
            artifact.arg(),
            "--space=0",
            "--basis=0",
            option,
            value,
        ]);
        assert!(result.status.success(), "{}", stderr(&result));
        let bytes = std::fs::read(artifact.path()).unwrap();
        verify_persistent_class(&bytes, ProofLimits::default()).unwrap()
    };
    let explicit = select("--threshold", "1");
    let recorded = select("--class-spaces", classes.arg());
    assert_eq!(explicit.threshold(), Some(1.0));
    assert_eq!(recorded.threshold(), Some(f64::INFINITY));
    assert_eq!(explicit.vertex_count(), 34);
    assert_eq!(recorded.vertex_count(), 34);
    assert_eq!(explicit.source(), recorded.source());
    assert_eq!(explicit.source().len(), 6);
    assert_eq!(explicit.source()[5].value(), f64::MAX);
}

#[test]
fn persistent_circular_cli_accepts_a_supplied_mod_two_lift() {
    let graph = essential_graph("persistent_circular_mod_two.spr");
    let class_artifact = TempFile::new("persistent_circular_mod_two.hspc", "");
    let class_output = run(&selected_workflow_args(
        "persistent-class",
        &graph,
        &class_artifact,
        "sparse",
        "1",
        "2",
    ));
    assert!(
        class_output.status.success(),
        "stderr: {}",
        stderr(&class_output)
    );
    let checked_class = verify_persistent_class(
        &std::fs::read(class_artifact.path()).unwrap(),
        ProofLimits::default(),
    )
    .unwrap();
    let mut lift_text = String::new();
    for term in checked_class.cocycle() {
        writeln!(
            lift_text,
            "{} {} {}",
            term.u(),
            term.v(),
            term.coefficient()
        )
        .unwrap();
    }
    let lift = TempFile::new("persistent_circular_mod_two.integral", &lift_text);
    let phases = TempFile::new("persistent_circular_mod_two.phase", "");
    let artifact = TempFile::new("persistent_circular_mod_two.hsph", "");
    let mut args =
        selected_workflow_args("persistent-circular", &graph, &artifact, "sparse", "1", "2");
    args.extend(["--integral-lift", lift.arg(), "--phases", phases.arg()]);
    let output = run(&args);
    assert!(output.status.success(), "stderr: {}", stderr(&output));
    let bytes = std::fs::read(artifact.path()).unwrap();
    assert!(is_persistent_coordinate(&bytes));
    let checked = verify_persistent_coordinate(&bytes, CircularProofLimits::default()).unwrap();
    assert_eq!(checked.modulus(), 2);
    assert_eq!(checked.class().interval().death, f64::INFINITY);
    assert!(checked.class().bounding_chain().is_empty());
    assert_eq!(
        std::fs::read_to_string(phases.path())
            .unwrap()
            .lines()
            .count(),
        4
    );
}

#[test]
fn persistent_circular_cli_uses_a_selected_representative_with_signed_lift_terms() {
    let graph = essential_graph("persistent_circular_representative.spr");
    let classes = TempFile::new("persistent_circular_representative.json", "");
    let computed = produce_representatives(&graph, &classes, "1", "5");
    assert!(computed.status.success(), "stderr: {}", stderr(&computed));

    let document: serde_json::Value =
        serde_json::from_slice(&std::fs::read(classes.path()).unwrap()).unwrap();
    let terms = document["spaces"][0]["basis"][0]["terms"]
        .as_array()
        .unwrap();
    let mut lift_text = String::new();
    for term in terms {
        let row = term.as_array().unwrap();
        let coefficient = row[2].as_u64().unwrap() as i64 - 5;
        writeln!(
            &mut lift_text,
            "{} {} {coefficient}",
            row[0].as_u64().unwrap(),
            row[1].as_u64().unwrap()
        )
        .unwrap();
    }
    assert!(lift_text.lines().any(|line| line.contains(" -")));
    let lift = TempFile::new("persistent_circular_representative.integral", &lift_text);
    let phases = TempFile::new("persistent_circular_representative.phase", "");
    let artifact = TempFile::new("persistent_circular_representative.hsph", "");
    let mut args =
        selected_workflow_args("persistent-circular", &graph, &artifact, "sparse", "1", "5");
    args.extend([
        "--class-spaces",
        classes.arg(),
        "--integral-lift",
        lift.arg(),
        "--phases",
        phases.arg(),
    ]);
    let output = run(&args);
    assert!(output.status.success(), "stderr: {}", stderr(&output));

    let checked = verify_persistent_coordinate(
        &std::fs::read(artifact.path()).unwrap(),
        CircularProofLimits::default(),
    )
    .unwrap();
    assert_eq!(checked.modulus(), 5);
    assert!(checked.class().interval().death.is_infinite());
}

#[test]
fn persistent_circular_cli_keeps_old_output_when_lift_parsing_fails() {
    let graph = essential_graph("persistent_circular_bad_lift.spr");
    let lift = TempFile::new("persistent_circular_bad_lift.integral", "1 0 1\n");
    let artifact = TempFile::new("persistent_circular_bad_lift.hsph", "previous output");
    let mut args =
        selected_workflow_args("persistent-circular", &graph, &artifact, "sparse", "1", "2");
    args.extend(["--integral-lift", lift.arg()]);
    let output = run(&args);
    assert!(!output.status.success());
    assert_eq!(
        std::fs::read_to_string(artifact.path()).unwrap(),
        "previous output"
    );
}

#[test]
fn persistent_class_cli_rejects_lexical_output_aliases_before_writing() {
    let graph = finite_graph("persistent_class_output_alias.spr");
    let artifact = TempFile::new("persistent_class_output_alias.hspc", "previous output");
    let record = artifact
        .path()
        .parent()
        .unwrap()
        .join(".")
        .join(artifact.path().file_name().unwrap());
    let output = run(&[
        "persistent-class",
        graph.path().to_str().unwrap(),
        artifact.path().to_str().unwrap(),
        "--format",
        "sparse",
        "--space",
        "0",
        "--basis",
        "0",
        "--record",
        record.to_str().unwrap(),
    ]);
    assert!(!output.status.success());
    assert!(stderr(&output).contains("refer to the same file"));
    assert_eq!(
        std::fs::read_to_string(artifact.path()).unwrap(),
        "previous output"
    );
}

#[test]
fn persistent_circular_cli_rejects_aliasing_artifact_and_phase_paths() {
    let graph = essential_graph("persistent_circular_output_alias.spr");
    let artifact = TempFile::new("persistent_circular_output_alias.hsph", "previous output");
    let phases = artifact
        .path()
        .parent()
        .unwrap()
        .join(".")
        .join(artifact.path().file_name().unwrap());
    let mut args =
        selected_workflow_args("persistent-circular", &graph, &artifact, "sparse", "1", "2");
    args.extend(["--phases", phases.to_str().unwrap()]);
    let output = run(&args);
    assert!(!output.status.success());
    assert!(stderr(&output).contains("refer to the same file"));
    assert_eq!(
        std::fs::read_to_string(artifact.path()).unwrap(),
        "previous output"
    );
}

#[test]
fn persistent_circular_cli_rejects_aliasing_record_and_phase_paths() {
    let graph = essential_graph("persistent_circular_record_phase_alias.spr");
    let artifact = TempFile::new("persistent_circular_record_phase.hsph", "");
    let record = TempFile::new("persistent_circular_record_phase.record", "previous record");
    let mut args =
        selected_workflow_args("persistent-circular", &graph, &artifact, "sparse", "1", "2");
    args.extend(["--record", record.arg(), "--phases", record.arg()]);
    let output = run(&args);
    assert!(!output.status.success());
    assert!(stderr(&output).contains("refer to the same file"));
    assert_eq!(
        std::fs::read_to_string(record.path()).unwrap(),
        "previous record"
    );
    assert_eq!(std::fs::read_to_string(artifact.path()).unwrap(), "");
}

#[test]
fn persistent_commands_reject_outputs_that_alias_class_spaces() {
    let graph = essential_graph("persistent_class_spaces_output_alias.spr");
    let classes = TempFile::new("persistent_class_spaces_output_alias.json", "");
    let computed = produce_representatives(&graph, &classes, "1", "5");
    assert!(computed.status.success(), "stderr: {}", stderr(&computed));
    let classes_before = std::fs::read(classes.path()).unwrap();

    let mut class_args =
        selected_workflow_args("persistent-class", &graph, &classes, "sparse", "1", "5");
    class_args.extend(["--class-spaces", classes.arg()]);
    let class_output = run(&class_args);
    assert!(!class_output.status.success());
    assert!(stderr(&class_output).contains("would overwrite input"));
    assert_eq!(std::fs::read(classes.path()).unwrap(), classes_before);

    let artifact = TempFile::new("persistent_circular_class_spaces_output_alias.hsph", "");
    let mut circular_args =
        selected_workflow_args("persistent-circular", &graph, &artifact, "sparse", "1", "5");
    circular_args.extend(["--class-spaces", classes.arg(), "--phases", classes.arg()]);
    let circular_output = run(&circular_args);
    assert!(!circular_output.status.success());
    assert!(stderr(&circular_output).contains("would overwrite input"));
    assert_eq!(std::fs::read(classes.path()).unwrap(), classes_before);
    assert_eq!(std::fs::read_to_string(artifact.path()).unwrap(), "");
}

#[cfg(unix)]
#[test]
fn persistent_class_cli_rejects_record_symlink_to_artifact() {
    use std::os::unix::fs::symlink;

    let graph = finite_graph("persistent_class_output_symlink.spr");
    let artifact = TempFile::new("persistent_class_output_symlink.hspc", "previous output");
    let record = TempFile::new("persistent_class_output_symlink.record", "");
    std::fs::remove_file(record.path()).unwrap();
    symlink(artifact.path(), record.path()).unwrap();
    let output = run(&[
        "persistent-class",
        graph.path().to_str().unwrap(),
        artifact.path().to_str().unwrap(),
        "--format",
        "sparse",
        "--space",
        "0",
        "--basis",
        "0",
        "--record",
        record.path().to_str().unwrap(),
    ]);
    assert!(!output.status.success());
    assert!(stderr(&output).contains("refer to the same file"));
    assert_eq!(
        std::fs::read_to_string(artifact.path()).unwrap(),
        "previous output"
    );
}

#[test]
fn supplied_classes_keep_the_default_threshold_and_full_source() {
    let points = TempFile::new("selection_default.csv", "0,0\n3,4\n6,0\n3,-4\n");
    let lower = TempFile::new("selection_default.lower", LOWER_DISTANCE_CHANGED);
    let sparse = finite_graph("selection_default.spr");
    let classes = TempFile::new("selection_default.json", "");
    let artifact = TempFile::new("selection_default.bin", "");
    for (graph, format, threshold) in [
        (&points, "point-cloud", Some(6.0)),
        (&lower, "lower-distance", Some(2.0)),
        (&sparse, "sparse", None),
    ] {
        let produced = run(&[
            graph.arg(),
            "--format",
            format,
            "--modulus",
            "5",
            "--representatives",
            classes.arg(),
        ]);
        assert!(produced.status.success(), "{}", stderr(&produced));
        let build = |workflow: &str, use_record: bool| {
            let mut args = vec![
                workflow,
                graph.arg(),
                artifact.arg(),
                "--format",
                format,
                "--space",
                "0",
                "--basis",
                "0",
            ];
            if use_record {
                args.extend(["--class-spaces", classes.arg()]);
            }
            let output = run(&args);
            assert!(output.status.success(), "{}", stderr(&output));
            std::fs::read(artifact.path()).unwrap()
        };
        let indexed = build("persistent-class", false);
        let indexed = verify_persistent_class(&indexed, ProofLimits::default()).unwrap();
        assert_eq!(indexed.threshold(), None);

        let bytes = build("persistent-class", true);
        let checked = verify_persistent_class(&bytes, ProofLimits::default()).unwrap();
        assert_eq!(checked.threshold(), threshold);
        assert_eq!(checked.source(), indexed.source());
        assert_eq!(checked.source().len(), 6);
        assert!(!checked.bounding_chain().is_empty());

        let bytes = build("persistent-circular", true);
        let coordinate =
            verify_persistent_coordinate(&bytes, CircularProofLimits::default()).unwrap();
        assert_eq!(coordinate.class(), &checked);
    }
}

#[test]
fn essential_dense_records_bind_the_full_input_between_distances() {
    let points = TempFile::new("selection_gap.csv", "0,0\n1,0\n1,1\n0,1\n");
    let lower = TempFile::new("selection_gap.lower", LOWER_DISTANCE_BASE);
    let classes = TempFile::new("selection_gap.json", "");
    let artifact = TempFile::new("selection_gap.hpc", "");
    for (graph, format) in [(&points, "point-cloud"), (&lower, "lower-distance")] {
        let produced = run(&[
            graph.arg(),
            "--format",
            format,
            "--threshold",
            "1.1",
            "--modulus",
            "5",
            "--representatives",
            classes.arg(),
        ]);
        assert!(produced.status.success(), "{}", stderr(&produced));
        let mut args =
            selected_workflow_args("persistent-class", graph, &artifact, format, "1.1", "5");
        args.extend(["--class-spaces", classes.arg()]);
        let result = run(&args);
        assert!(result.status.success(), "{}", stderr(&result));
        let bytes = std::fs::read(artifact.path()).unwrap();
        let checked = verify_persistent_class(&bytes, ProofLimits::default()).unwrap();
        assert_eq!(checked.scale(), 1.0);
        assert_eq!(checked.source().len(), 6);
        assert!(checked.interval().death.is_infinite());
    }
}

#[test]
fn proof_size_check_counts_finite_edges_before_loading_class_records() {
    let output = TempFile::new("size.hspc", "previous proof");
    let classes = TempFile::new("invalid-classes.json", "invalid");
    for (format, contents) in [
        ("lower-distance", "1 2 1 1 2 1\n"),
        ("sparse", FINITE_GRAPH),
        ("point-cloud", "0 0\n1 0\n1 1\n0 1\n"),
    ] {
        let input = TempFile::new(&format!("budget-{format}.txt"), contents);
        let mut args =
            selected_workflow_args("persistent-class", &input, &output, format, "1", "47");
        args.extend([
            "--class-spaces",
            classes.arg(),
            "--max-artifact-bytes",
            "350",
        ]);
        let result = run(&args);
        assert!(!result.status.success());
        assert!(
            stderr(&result).contains("at least 393 bytes"),
            "{}",
            stderr(&result)
        );
    }
    assert_eq!(
        std::fs::read_to_string(output.arg()).unwrap(),
        "previous proof"
    );
}

#[test]
fn negative_zero_cutoff_replays_the_selected_class() {
    let graph = TempFile::new("zero.spr", "0 1 0\n1 2 0\n2 3 0\n0 3 0\n0 2 1\n");
    let classes = TempFile::new("zero.json", "");
    let computed = run(&[
        graph.arg(),
        "--format=sparse",
        "--threshold=-0",
        "--modulus=47",
        "--representatives",
        classes.arg(),
    ]);
    assert!(computed.status.success(), "{}", stderr(&computed));
    let output = TempFile::new("zero.proof", "");
    let fixed = run(&[
        "circular",
        graph.arg(),
        classes.arg(),
        output.arg(),
        "--format=sparse",
        "--class",
        "0",
        "0",
        "--at=-0",
    ]);
    assert!(fixed.status.success(), "{}", stderr(&fixed));
    verify_circular_coordinate(
        &std::fs::read(output.path()).unwrap(),
        CircularProofLimits::default(),
    )
    .unwrap();
    let selected = run(&[
        "persistent-class",
        graph.arg(),
        output.arg(),
        "--format=sparse",
        "--threshold=-0",
        "--class-spaces",
        classes.arg(),
        "--space=0",
        "--basis=0",
    ]);
    assert!(selected.status.success(), "{}", stderr(&selected));
    let bytes = std::fs::read(output.path()).unwrap();
    let checked = verify_persistent_class(&bytes, ProofLimits::default()).unwrap();
    assert_eq!(checked.threshold().map(f64::to_bits), Some(0));
}
