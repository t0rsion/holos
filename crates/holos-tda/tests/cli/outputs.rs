use super::*;

const CYCLE_GRAPH: &str = "0 1 1\n1 2 1\n2 3 1\n3 4 1\n4 5 1\n5 6 1\n6 7 1\n0 7 1\n";

impl TempFile {
    fn assert_contents(&self, expected: &str) {
        assert_eq!(std::fs::read_to_string(self.path()).unwrap(), expected);
    }
}

fn assert_alias(out: Output) {
    assert!(!out.status.success());
    assert!(
        stderr(&out).contains("refer to the same file"),
        "{}",
        stderr(&out)
    );
}

#[test]
fn reject_relative_output_aliases_before_writing() {
    let graph = TempFile::new("relative_paths.spr", CYCLE_GRAPH);
    let cocycle = TempFile::new("relative_paths.cocycle", "0 1 1\n");
    let artifact = TempFile::new("relative_paths.proof", "previous artifact");
    let relative = artifact.path().file_name().unwrap().to_str().unwrap();
    for args in [
        vec![
            "circular",
            graph.arg(),
            cocycle.arg(),
            artifact.arg(),
            "--at",
            "1",
            "--phases",
            relative,
        ],
        vec![
            "bipersistence",
            graph.arg(),
            artifact.arg(),
            "--report",
            relative,
        ],
    ] {
        let out = Command::new(BIN)
            .current_dir(artifact.path().parent().unwrap())
            .args(args)
            .args(["--format", "sparse"])
            .output()
            .unwrap();
        assert_alias(out);
        artifact.assert_contents("previous artifact");
    }
}

#[cfg(unix)]
#[test]
fn circular_cli_rejects_symlinked_phase_outputs_before_writing() {
    use std::os::unix::fs::symlink;

    let graph = TempFile::new("circular_phase_symlink.spr", CYCLE_GRAPH);
    let cocycle = TempFile::new("circular_phase_symlink.cocycle", "0 1 1\n");
    let artifact = TempFile::new("circular_phase_symlink.hcc", "previous artifact");
    let phase_path = TempFile::new("circular_phase_symlink.phase", "previous phase");
    let continued = TempFile::new("circular_phase_symlink.continued", "");
    std::fs::remove_file(continued.path()).unwrap();
    symlink(phase_path.path(), continued.path()).unwrap();

    assert_alias(run(&[
        "circular",
        graph.arg(),
        cocycle.arg(),
        artifact.arg(),
        "--format",
        "sparse",
        "--at",
        "1",
        "--phases",
        phase_path.arg(),
        "--continue-to",
        graph.arg(),
        "--continued-phases",
        continued.arg(),
    ]));
    phase_path.assert_contents("previous phase");
    artifact.assert_contents("previous artifact");
}

#[test]
fn circular_cli_keeps_phase_outputs_on_continuation_failure() {
    let graph = TempFile::new("circular_failed_continuation.spr", CYCLE_GRAPH);
    let path = TempFile::new(
        "circular_failed_continuation_path.spr",
        "0 1 1\n1 2 1\n2 3 1\n3 4 1\n4 5 1\n5 6 1\n6 7 1\n",
    );
    let cocycle = TempFile::new("circular_failed_continuation.cocycle", "0 1 1\n");
    let artifact = TempFile::new("circular_failed_continuation.hcc", "previous artifact");
    let phases = TempFile::new("circular_failed_continuation.phase", "previous phase");
    let continued = TempFile::new(
        "circular_failed_continuation.continued",
        "previous continued phase",
    );
    let out = run(&[
        "circular",
        graph.arg(),
        cocycle.arg(),
        artifact.arg(),
        "--format",
        "sparse",
        "--at",
        "1",
        "--continue-to",
        path.arg(),
        "--phases",
        phases.arg(),
        "--continued-phases",
        continued.arg(),
    ]);
    assert!(!out.status.success());
    assert!(
        stderr(&out).contains("continued phases need a unique continuation"),
        "{}",
        stderr(&out)
    );
    artifact.assert_contents("previous artifact");
    phases.assert_contents("previous phase");
    continued.assert_contents("previous continued phase");
}

#[test]
fn bipersistence_rejects_report_as_artifact_directory() {
    let graph = TempFile::new("bipersistence_parent.spr", CYCLE_GRAPH);
    let report = TempFile::new("bipersistence_parent.json", "previous report");
    let artifact = report.path().join("module.hbp");
    let out = run(&[
        "bipersistence",
        graph.arg(),
        artifact.to_str().unwrap(),
        "--format",
        "sparse",
        "--report",
        report.arg(),
    ]);
    assert!(!out.status.success());
    assert!(stderr(&out).contains("is not a directory"));
    report.assert_contents("previous report");
}

#[test]
fn bipersistence_cli_keeps_report_when_artifact_encoding_fails() {
    let graph = TempFile::new("bipersistence_encoding_failure.spr", CYCLE_GRAPH);
    let artifact = TempFile::new("bipersistence_encoding_failure.hbp", "previous artifact");
    let report = TempFile::new("bipersistence_encoding_failure.json", "previous report");
    let out = run(&[
        "bipersistence",
        graph.arg(),
        artifact.arg(),
        "--format",
        "sparse",
        "--report",
        report.arg(),
        "--max-artifact-bytes",
        "1",
    ]);
    assert!(!out.status.success());
    artifact.assert_contents("previous artifact");
    report.assert_contents("previous report");
}

#[cfg(unix)]
#[test]
fn bipersistence_cli_rejects_report_symlink_to_artifact() {
    use std::os::unix::fs::symlink;

    let graph = TempFile::new("bipersistence_report_symlink.spr", CYCLE_GRAPH);
    let artifact = TempFile::new("bipersistence_report_symlink.hbp", "previous artifact");
    let report = TempFile::new("bipersistence_report_symlink.json", "");
    std::fs::remove_file(report.path()).unwrap();
    symlink(artifact.path(), report.path()).unwrap();

    assert_alias(run(&[
        "bipersistence",
        graph.arg(),
        artifact.arg(),
        "--format",
        "sparse",
        "--report",
        report.arg(),
    ]));
    artifact.assert_contents("previous artifact");
}

#[test]
fn cycle_output_cannot_overwrite_the_source() {
    let input = TempFile::new("cycle_source.spr", CYCLE_GRAPH);
    let path = input.arg();
    let out = run(&[path, "--format", "sparse", "--cycles", path]);
    assert!(!out.status.success());
    assert!(
        stderr(&out).contains("would overwrite input"),
        "{}",
        stderr(&out)
    );
    input.assert_contents(CYCLE_GRAPH);
}

#[test]
fn collapse_rejects_certificate_as_representatives_directory() {
    let graph = TempFile::new("collapse_parent.spr", CYCLE_GRAPH);
    let certificate = TempFile::new("collapse_parent.hcol", "previous certificate");
    let classes = certificate.path().join("classes.json");
    let out = run(&[
        graph.arg(),
        "--format",
        "sparse",
        "--collapse-edges",
        "--collapse-certificate",
        certificate.arg(),
        "--representatives",
        classes.to_str().unwrap(),
    ]);
    assert!(!out.status.success());
    assert!(stderr(&out).contains("is not a directory"));
    certificate.assert_contents("previous certificate");
}

#[test]
fn collapse_rejects_missing_directory_before_writing_the_certificate() {
    let graph = TempFile::new("collapse_slash.spr", CYCLE_GRAPH);
    let certificate = TempFile::new("collapse_slash.hcol", "previous certificate");
    for suffix in ["/", "/."] {
        let classes = format!("{}.json{suffix}", certificate.arg());
        let out = run(&[
            graph.arg(),
            "--format",
            "sparse",
            "--collapse-edges",
            "--collapse-certificate",
            certificate.arg(),
            "--representatives",
            &classes,
        ]);
        assert!(!out.status.success());
        assert!(stderr(&out).contains("has no file name"));
        certificate.assert_contents("previous certificate");
    }
}

#[test]
fn diagram_sidecars_must_have_different_paths() {
    let input = TempFile::new("diagram.spr", CYCLE_GRAPH);
    let output = TempFile::new("diagram.record", "previous output");
    let path = output.arg();
    assert_alias(run(&[
        input.arg(),
        "--format",
        "sparse",
        "--collapse-edges",
        "--collapse-certificate",
        path,
        "--representatives",
        path,
    ]));
    output.assert_contents("previous output");
}

#[test]
fn help_lists_workflows_and_explains_how_to_check_a_class() {
    let help = run(&["--help"]);
    assert!(help.status.success());
    for name in [
        "persistent-class",
        "cohomology",
        "bipersistence",
        "verify-collapse",
    ] {
        assert!(stdout(&help).contains(name));
    }
    let selected = run(&["help", "persistent-class"]);
    assert!(selected.status.success());
    assert!(stdout(&selected).contains("holos-check OUTPUT"));
    assert_eq!(selected.stdout, run(&["persistent-class", "--help"]).stdout);
}

#[cfg(unix)]
#[test]
fn persistent_outputs_stage_all_files_before_replacement() {
    let graph = TempFile::new("stage.spr", CYCLE_GRAPH);
    let artifact = TempFile::new("stage.hsph", "old proof");
    let record = TempFile::new("stage.json", "old record");
    let save = |phases: &TempFile| {
        run(&[
            "persistent-circular",
            graph.arg(),
            artifact.arg(),
            "--format=sparse",
            "--space=0",
            "--basis=0",
            "--phases",
            phases.arg(),
            "--record",
            record.arg(),
        ])
    };
    let phase_path = |len| {
        let mut name = format!("phase-{}-", std::process::id());
        name.push_str(&"a".repeat(len - name.len()));
        TempFile(std::env::temp_dir().join(name))
    };
    let invalid = phase_path(5000);
    let failed = save(&invalid);
    assert!(!failed.status.success());
    assert!(
        stderr(&failed).contains(invalid.arg()),
        "{}",
        stderr(&failed)
    );
    artifact.assert_contents("old proof");
    record.assert_contents("old record");

    let phases = phase_path(250);
    let output = save(&phases);
    assert!(output.status.success(), "{}", stderr(&output));
    let bytes = std::fs::read(artifact.path()).unwrap();
    verify_persistent_coordinate(&bytes, CircularProofLimits::default()).unwrap();
    assert_eq!(
        std::fs::read_to_string(phases.path())
            .unwrap()
            .lines()
            .count(),
        8
    );
    assert!(
        std::fs::read_to_string(record.path())
            .unwrap()
            .contains("class_id")
    );
}
