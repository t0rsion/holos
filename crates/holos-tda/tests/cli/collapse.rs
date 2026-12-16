use super::*;

#[test]
fn collapse_edges_keeps_the_diagram_and_reports_stats() {
    // Nine points on a 3x3 grid: dense enough that the collapse removes
    // edges, small enough to stay a quick run. The diagram may not move.
    let f = TempFile::new("grid.csv", "0 0\n1 0\n2 0\n0 1\n1 1\n2 1\n0 2\n1 2\n2 2\n");
    let path = f.path().to_str().unwrap();
    let plain = run(&[path, "--dim", "2"]);
    let collapsed = run(&[path, "--dim", "2", "--collapse-edges"]);
    assert!(plain.status.success(), "stderr: {}", stderr(&plain));
    assert!(collapsed.status.success(), "stderr: {}", stderr(&collapsed));
    assert_eq!(
        stdout(&plain),
        stdout(&collapsed),
        "--collapse-edges changed the diagram"
    );
    assert!(
        !stderr(&plain).contains("collapse:"),
        "collapse statistics without the flag: {}",
        stderr(&plain)
    );

    let err = stderr(&collapsed);
    let kept = line_starting(&err, "collapse: kept");
    let n = numbers(&kept);
    assert_eq!(n.len(), 4, "unexpected statistics line: {kept}");
    assert_eq!(
        n[0] + n[2],
        n[1],
        "kept plus removed must be the input: {kept}"
    );
    assert!(n[2] > 0, "the grid must yield removals: {kept}");
    assert!(n[3] >= 2, "a removal needs a following empty pass: {kept}");
    assert!(kept.ends_with("passes"), "expected pass wording: {kept}");

    let detail = line_starting(&err, "collapse detail:");
    assert!(detail.contains("edge tests"), "{detail}");
    assert!(detail.contains("witness segments"), "{detail}");
    assert_eq!(
        numbers(&detail).len(),
        3,
        "unexpected detail line: {detail}"
    );

    let serial_detail = detail.clone();
    for threads in ["1", "4"] {
        let out = run(&[path, "--dim", "2", "--collapse-edges", "--threads", threads]);
        assert!(out.status.success(), "stderr: {}", stderr(&out));
        assert_eq!(
            stdout(&plain),
            stdout(&out),
            "at {threads} threads changed the diagram"
        );
        let kept = line_starting(&stderr(&out), "collapse: kept");
        assert!(kept.ends_with("passes"), "expected passes wording: {kept}");
        let this_detail = line_starting(&stderr(&out), "collapse detail:");
        assert_eq!(this_detail, serial_detail, "serial detail must not move");
    }
}

#[test]
fn portable_collapse_artifact_verifies_in_a_separate_command() {
    let input = TempFile::new("artifact_k4.lower", "1\n1 1\n1 1 1\n");
    let artifact = TempFile::new("artifact.hcol", "");
    let input_path = input.path().to_str().unwrap();
    let artifact_path = artifact.path().to_str().unwrap();

    let produce = run(&[
        input_path,
        "--dim",
        "2",
        "--collapse-edges",
        "--collapse-certificate",
        artifact_path,
    ]);
    assert!(produce.status.success(), "stderr: {}", stderr(&produce));
    assert!(
        stderr(&produce).contains("collapse artifact: wrote"),
        "{}",
        stderr(&produce)
    );
    assert_eq!(
        line_starting(&stderr(&produce), "Verify with "),
        "Verify with `holos verify-collapse --format lower-distance -- INPUT ARTIFACT`"
    );

    let verify = run(&["verify-collapse", input_path, artifact_path]);
    assert!(verify.status.success(), "stderr: {}", stderr(&verify));
    assert!(
        stdout(&verify).contains("verified collapse artifact: algorithm version 1"),
        "{}",
        stdout(&verify)
    );

    let other = TempFile::new("artifact_other.lower", "2\n2 2\n2 2 2\n");
    let wrong = run(&[
        "verify-collapse",
        other.path().to_str().unwrap(),
        artifact_path,
    ]);
    assert!(!wrong.status.success());
    assert!(
        stderr(&wrong).contains("artifact binding"),
        "{}",
        stderr(&wrong)
    );

    let bare = run(&[input_path, "--collapse-certificate", artifact_path]);
    assert!(!bare.status.success());
    assert!(
        stderr(&bare).contains("requires --collapse-edges"),
        "{}",
        stderr(&bare)
    );
}

#[test]
fn collapse_verification_hint_preserves_explicit_format_and_threshold() {
    let input = TempFile::new("collapse_sparse.csv", "0 1 1\n0 2 2\n1 2 1\n");
    let artifact = TempFile::new("collapse_sparse.hcol", "");
    let produce = run(&[
        input.arg(),
        "--format",
        "sparse",
        "--threshold=1.5",
        "--collapse-edges",
        "--collapse-certificate",
        artifact.arg(),
    ]);
    assert!(produce.status.success(), "{}", stderr(&produce));

    let command = "verify-collapse --format sparse --threshold=1.5 --";
    assert_eq!(
        line_starting(&stderr(&produce), "Verify with "),
        format!("Verify with `holos {command} INPUT ARTIFACT`")
    );
    replay_collapse(command, &input, &artifact);
}

fn replay_collapse(command: &str, input: &TempFile, artifact: &TempFile) {
    let args: Vec<_> = command
        .split_ascii_whitespace()
        .chain([input.arg(), artifact.arg()])
        .collect();
    let verify = run(&args);
    assert!(verify.status.success(), "{}", stderr(&verify));
}

#[test]
fn sparse_collapse_verification_binds_trailing_isolates() {
    let input = TempFile::new("collapse_isolate.sparse", "0 1 1\n0 2 1\n1 2 1\n");
    let artifact = TempFile::new("collapse_isolate.hcol", "");
    let produce = run(&[
        input.arg(),
        "--format",
        "sparse",
        "--vertex-count",
        "4",
        "--collapse-edges",
        "--collapse-certificate",
        artifact.arg(),
    ]);
    assert!(produce.status.success(), "{}", stderr(&produce));
    assert_eq!(
        dim_section(&stdout(&produce), 0),
        " [0,1)\n [0,1)\n [0, )\n [0, )\n"
    );

    let hint = line_starting(&stderr(&produce), "Verify with ");
    let command = hint
        .strip_prefix("Verify with `holos ")
        .unwrap()
        .strip_suffix(" INPUT ARTIFACT`")
        .unwrap();
    assert!(command.contains("--vertex-count"), "{hint}");
    replay_collapse(command, &input, &artifact);

    let omitted = run(&[
        "verify-collapse",
        "--format=sparse",
        input.arg(),
        artifact.arg(),
    ]);
    assert!(!omitted.status.success());
}

#[test]
fn collapse_with_representatives_preserves_an_implicit_threshold() {
    let points = TempFile::new("collapsed_classes.csv", "0 0\n1 0\n1 1\n0 1\n0.5 0.5\n");
    let proof = TempFile::new("collapsed_classes.hcol", "");
    let classes = TempFile::new("collapsed_classes.json", "");
    let out = run(&[
        points.arg(),
        "--collapse-edges",
        "--collapse-certificate",
        proof.arg(),
        "--representatives",
        classes.arg(),
    ]);
    assert!(out.status.success(), "{}", stderr(&out));
    let verified = run(&["verify-collapse", points.arg(), proof.arg()]);
    assert!(verified.status.success(), "{}", stderr(&verified));
}
