use super::*;

#[test]
fn cycles_write_one_cycle_per_h1_bar() {
    let input = TempFile::new("cycles_square.csv", "0 0\n1 0\n1 1\n0 1\n");
    let cycles = TempFile::new("cycles.json", "");
    let out = run(&[
        input.path().to_str().unwrap(),
        "--dim",
        "1",
        "--threshold",
        "1",
        "--cycles",
        cycles.path().to_str().unwrap(),
    ]);
    assert!(out.status.success(), "stderr: {}", stderr(&out));
    assert!(
        stderr(&out).contains("H1 cycles: wrote 1 cycles"),
        "{}",
        stderr(&out)
    );
    let json = std::fs::read_to_string(cycles.path()).unwrap();
    assert!(
        json.contains("\"format\": \"holos-h1-cycles-v1\""),
        "{json}"
    );
    assert!(json.contains("\"essential\": true"), "{json}");
    assert!(json.contains("\"birth_edge\""), "{json}");
}

#[test]
fn cycles_and_representatives_match_separate_cli_calls() {
    let input = TempFile::new("cycles_joint_square.csv", "0 0\n1 0\n1 1\n0 1\n");
    let cycles = TempFile::new("joint_cycles.json", "");
    let classes = TempFile::new("joint_classes.json", "");
    for threshold in [&[][..], &["--threshold", "1"][..]] {
        let compute = |flags: &[&str]| {
            let out = run(&[&[input.arg()], threshold, flags].concat());
            assert!(out.status.success(), "{}", stderr(&out));
            out.stdout
        };
        let joint = compute(&["--cycles", cycles.arg(), "--representatives", classes.arg()]);
        let expected_cycles = std::fs::read(cycles.path()).unwrap();
        let expected_classes = std::fs::read(classes.path()).unwrap();
        assert_eq!(compute(&["--cycles", cycles.arg()]), joint);
        assert_eq!(compute(&["--representatives", classes.arg()]), joint);
        assert_eq!(std::fs::read(cycles.path()).unwrap(), expected_cycles);
        assert_eq!(std::fs::read(classes.path()).unwrap(), expected_classes);
    }
}

#[cfg(unix)]
#[test]
fn diagram_outputs_keep_the_first_file_when_staging_the_second_fails() {
    let input = TempFile::new("stage_square.csv", "0 0\n1 0\n1 1\n0 1\n");
    let first = TempFile::new("stage_first", "previous output");
    let invalid = TempFile(std::env::temp_dir().join("a".repeat(5000)));
    let check = |flags: &[&str]| {
        let args = [&[input.arg(), "--threshold", "1"], flags, &[invalid.arg()]].concat();
        let out = run(&args);
        assert!(!out.status.success());
        assert!(stderr(&out).contains(invalid.arg()), "{}", stderr(&out));
        assert!(!stderr(&out).contains("wrote "));
        assert_eq!(std::fs::read(first.path()).unwrap(), b"previous output");
    };
    check(&["--representatives", first.arg(), "--cycles"]);
    check(&[
        "--collapse-edges",
        "--collapse-certificate",
        first.arg(),
        "--representatives",
    ]);
}

#[test]
fn cycles_reject_collapse_and_dimension_zero() {
    let input = TempFile::new("cycles_reject.csv", "0 0\n1 0\n1 1\n0 1\n");
    let cycles = TempFile::new("cycles_reject.json", "");
    let input_path = input.path().to_str().unwrap();
    let cycles_path = cycles.path().to_str().unwrap();
    let collapsed = run(&[input_path, "--collapse-edges", "--cycles", cycles_path]);
    assert!(!collapsed.status.success());
    assert!(
        stderr(&collapsed).contains("--cycles does not support --collapse-edges"),
        "{}",
        stderr(&collapsed)
    );
    let flat = run(&[input_path, "--dim", "0", "--cycles", cycles_path]);
    assert!(!flat.status.success());
    assert!(
        stderr(&flat).contains("--cycles requires --dim of at least 1"),
        "{}",
        stderr(&flat)
    );
}
