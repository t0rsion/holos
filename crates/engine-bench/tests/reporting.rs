use std::fs;
use std::path::Path;
use std::process::{self, Command};

#[test]
fn config_reports_input_kind_and_thread_count() {
    let path = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("points-{}.csv", process::id()));
    fs::write(&path, "0\n1\n3\n").unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_engine-bench"))
        .arg("--input")
        .arg(&path)
        .args(["--threshold", "1", "--threads", "2", "--reps", "1"])
        .output()
        .unwrap();
    fs::remove_file(path).unwrap();
    assert!(output.status.success(), "{output:?}");
    let stdout = String::from_utf8(output.stdout).unwrap();
    assert!(stdout.contains(" graph_edges=1 "));
    assert!(stdout.contains("engine=dense input_kind=distance_matrix threads=2 "));
    assert!(stdout.contains("engine=sparse input_kind=thresholded_graph threads=2 "));
}
