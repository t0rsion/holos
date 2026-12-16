use super::*;
use holos_tda_check::verify_explicit_persistence_with_simplices;

#[test]
fn explicit_rows_keep_original_labels_and_omit_the_triangle() {
    let input = TempFile::new(
        "boundary.txt",
        "# grade and labels\n1 7 42\n0 2\n0 42\n1 2 7\n0 7\n1 2 42\n",
    );
    let proof = TempFile::new("boundary.hexp", "");
    let out = run(&[
        "explicit",
        input.arg(),
        proof.arg(),
        "--modulus",
        "3",
        "--output",
        "csv",
    ]);
    assert!(out.status.success(), "{}", stderr(&out));
    assert_eq!(
        stdout(&out),
        "dim,birth,death\n0,0,1\n0,0,1\n0,0,inf\n1,1,inf\n"
    );
    let bytes = std::fs::read(proof.path()).unwrap();
    let (summary, source) =
        verify_explicit_persistence_with_simplices(&bytes, ProofLimits::default()).unwrap();
    assert_eq!(summary.simplex_counts, [3, 3, 0]);
    assert_eq!(summary.modulus, 3);
    let mut labels = source
        .rows()
        .filter(|(_, v)| v.len() == 1)
        .map(|(_, v)| v[0])
        .collect::<Vec<_>>();
    labels.sort_unstable();
    assert_eq!(labels, [2, 7, 42]);
}

#[test]
fn explicit_rejects_bad_rows_before_replacing_a_proof() {
    let proof = TempFile::new("bad_rows.hexp", "original");
    for (rows, diagnostic) in [
        ("0 1\n1 1 2\n", "vertex"),
        ("0 1\n0 1\n", "more than once"),
        ("0 1\n2 2\n1 1 2\n", "face"),
        ("0 1\n0 2\n1 2 1\n", "vertex key"),
        ("# header\n-1 1\n", ":2:"),
        ("NaN 1\n", "finite"),
        ("0 1.5\n", "vertex label"),
        ("1\n", "grade followed by vertex labels"),
    ] {
        let input = TempFile::new("bad_rows.txt", rows);
        let out = run(&["explicit", input.arg(), proof.arg()]);
        assert!(!out.status.success(), "{rows}");
        assert!(stderr(&out).contains(diagnostic), "{}", stderr(&out));
        assert!(out.stdout.is_empty());
        assert_eq!(std::fs::read(proof.path()).unwrap(), b"original");
    }
}

#[test]
fn explicit_rejects_invalid_options_and_path_aliases() {
    let input = TempFile::new("same_complex.txt", "0 42\n");
    let proof = TempFile::new("same_complex.hexp", "old");
    for arg in ["--modulus=4", "--dim=9"] {
        let out = run(&["explicit", input.arg(), proof.arg(), arg]);
        assert!(!out.status.success());
        assert_eq!(std::fs::read(proof.path()).unwrap(), b"old");
    }
    let out = run(&["explicit", input.arg(), input.arg()]);
    assert!(!out.status.success());
    assert_eq!(std::fs::read(input.path()).unwrap(), b"0 42\n");
}
