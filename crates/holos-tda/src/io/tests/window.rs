use super::*;

#[test]
fn growing_file_returns_each_row_after_the_length_probe() {
    let rows = "2\n3\n4\n";
    let tail = "8".repeat(30);
    for prefix in ["", "1\n"] {
        let f = TempFile::new("win_growing.lower", prefix);
        let mut windows = Windows::new(std::fs::File::open(f.path()).unwrap(), 8);
        std::fs::write(f.path(), format!("{prefix}{rows}{tail}")).unwrap();
        let mut buf = Vec::new();
        for expected in [prefix, "2\n", "3\n", "4\n", tail.as_str()] {
            if expected.is_empty() {
                continue;
            }
            assert!(windows.next_into(&mut buf).unwrap());
            assert_eq!(buf, expected.as_bytes());
        }
        assert!(!windows.next_into(&mut buf).unwrap());
        assert!(buf.is_empty());
    }
}

#[cfg(unix)]
#[test]
fn open_stream_returns_a_complete_line_without_waiting_for_eof() {
    use std::io::Write;
    use std::os::fd::OwnedFd;
    use std::os::unix::net::UnixStream;
    use std::time::Duration;

    let (mut writer, reader) = UnixStream::pair().unwrap();
    reader
        .set_read_timeout(Some(Duration::from_secs(2)))
        .unwrap();
    let mut windows = Windows::new(std::fs::File::from(OwnedFd::from(reader)), 64);
    let mut buf = Vec::new();
    for row in [b"bad\n", b"ok\r\n"] {
        writer.write_all(row).unwrap();
        assert!(windows.next_into(&mut buf).unwrap());
        assert_eq!(buf, row);
    }
}

#[test]
fn truncated_file_returns_the_carry_and_partial_read_once() {
    let f = TempFile::new("win_truncated.lower", "1\n23456789");
    let mut windows = Windows::new(std::fs::File::open(f.path()).unwrap(), 4);
    let mut buf = Vec::new();
    assert!(windows.next_into(&mut buf).unwrap());
    assert_eq!(buf, b"1\n");
    std::fs::write(f.path(), "1\n234").unwrap();
    assert!(windows.next_into(&mut buf).unwrap());
    assert_eq!(buf, b"234");
    assert!(!windows.next_into(&mut buf).unwrap());
    assert!(buf.is_empty());
}

/// The window reader against the one-window parse, at a window of 64
/// bytes so a small file crosses many windows: a line longer than the
/// window, a missing final newline, and a bad token in a late window.
#[test]
fn windows_give_the_one_window_parse() {
    let mut text = String::new();
    for i in 0..400 {
        text.push_str(&format!("{}.5 {}e-3\n", i, i * 7));
    }
    text.push_str(&"1.0 ".repeat(100));
    text.push_str("\n# comment\n\n2.0 3.0");
    let f = TempFile::new("win_ok.lower", &text);
    let file = std::fs::File::open(f.path()).unwrap();
    let mut windows = Windows::new(file, 64);
    let mut joined = Vec::new();
    let mut buf = Vec::new();
    let mut count = 0;
    while windows.next_into(&mut buf).unwrap() {
        assert!(buf.ends_with(b"\n") || joined.len() + buf.len() == text.len());
        joined.extend_from_slice(&buf);
        count += 1;
    }
    assert_eq!(joined, text.as_bytes());
    assert!(count > 10, "{count} windows");
    for threads in [1, 3] {
        let mut sink = CondensedSink::new(threads);
        let mut windows = Windows::new(std::fs::File::open(f.path()).unwrap(), 64);
        let mut first_line = 1;
        let mut buf = Vec::new();
        while windows.next_into(&mut buf).unwrap() {
            let chunk = std::str::from_utf8(&buf).unwrap();
            sink.window("t", first_line, chunk).unwrap();
            first_line += buf.iter().filter(|&&b| b == b'\n').count();
        }
        assert_eq!(sink.data, parse_condensed("t", &text, 1).unwrap());
    }
    let bad = format!("{text}\n7 8 x\n");
    let f = TempFile::new("win_bad.lower", &bad);
    for threads in [1, 4] {
        let err = read_lower_distance_matrix(f.path(), threads)
            .unwrap_err()
            .to_string();
        let serial = parse_condensed("t", &bad, 1).unwrap_err().to_string();
        let expected = ":405: not a number: \"x\"";
        assert!(err.ends_with(expected), "{err}");
        assert!(serial.ends_with(expected), "{serial}");
    }
}

#[test]
fn matrix_windows_mix_inline_and_parallel_rows() {
    for workers in [1, 4] {
        let mut condensed = CondensedSink::new(workers);
        let mut sparse = TripletSink::new(workers);
        let mut first = 1;
        for (limit, text) in [
            (0, ""),
            (0, "# no newline"),
            (0, "# empty\r\n\n"),
            (usize::MAX, "9 1 2\r\n"),
            (0, "# skip\n1 2 3\n3 4 5\n"),
            (usize::MAX, "6\u{a0}1 7"),
        ] {
            condensed.parse.min_bytes = limit;
            sparse.parse.min_bytes = limit;
            let count = text.matches('\n').count();
            assert_eq!(condensed.window("t", first, text).unwrap(), count);
            assert_eq!(sparse.window("t", first, text).unwrap(), count);
            first += count;
        }
        assert_eq!(
            condensed.data,
            [9.0, 1.0, 2.0, 1.0, 2.0, 3.0, 3.0, 4.0, 5.0, 6.0, 1.0, 7.0]
        );
        assert_eq!(sparse.n, 10);
        assert_eq!(
            sparse.triplets,
            [(9, 1, 2.0), (1, 2, 3.0), (3, 4, 5.0), (6, 1, 7.0)]
        );
    }
}

#[cfg(feature = "cli")]
#[test]
fn clipped_lower_matches_the_full_reader_across_chunks_and_windows() {
    use crate::distances::LowerTriangle;

    let gap = format!("#{}\n", "x".repeat(MIN_PARALLEL_BYTES / 2));
    let prefix = "inf ".repeat(33 * 32 / 2 - 6);
    let text = format!("{prefix}9,1\n{gap}0.5\n{gap}8\n{gap}0.25\n{gap}-0");
    let file = TempFile::new("clipped.lower", &text);
    let full = read_lower_distance_matrix(file.path(), 1).unwrap();
    let LowerInput::Packed(clipped) = read_lower(file.path(), 4, Some(1.0)).unwrap() else {
        panic!("expected packed input");
    };
    assert_eq!(clipped.len(), full.len());
    assert!(clipped.edges_at(f64::INFINITY).eq(full.edges_at(1.0)));

    for (middle, last) in [("-1", ""), ("NaN", "-1"), ("-1 first", "second")] {
        let text = format!("{prefix}inf inf inf 9\n{gap}{middle}\n{gap}{last}");
        let file = TempFile::new("clipped_bad.lower", &text);
        let expected = read_lower_distance_matrix(file.path(), 1).unwrap_err();
        let actual = read_lower(file.path(), 4, Some(1.0)).err().unwrap();
        assert_eq!(actual.to_string(), expected.to_string());
    }
}

#[cfg(feature = "cli")]
#[test]
fn short_windows_do_not_commit_a_dense_tail_to_packed_storage() {
    let gap = format!("#{}\n", "x".repeat(2 << 20));
    for count in [0, 100] {
        let head = "1 ".repeat(count);
        let tail = "1 ".repeat(64 * 63 / 2 - count);
        let file = TempFile::new("dense.lower", &format!("{head}\n{gap}{tail}"));
        let matrix = read_lower(file.path(), 1, Some(1.0)).unwrap();
        assert!(matches!(matrix, LowerInput::Full(_)));
    }
}

#[cfg(feature = "cli")]
#[test]
fn a_biased_sample_cannot_change_the_threshold_graph() {
    use crate::distances::LowerTriangle;

    for (head, tail) in [("0 ", "2 "), ("2 ", "0 ")] {
        let text = head.repeat(512) + &tail.repeat(1504);
        let file = TempFile::new("uneven.lower", &text);
        let expected = read_lower_distance_matrix(file.path(), 1)
            .unwrap()
            .to_sparse_at(1.0)
            .unwrap();
        let graph = match read_lower(file.path(), 4, Some(1.0)).unwrap() {
            LowerInput::Full(dense) => dense.to_sparse_at(1.0).unwrap(),
            LowerInput::Packed(packed) => packed.graph_at(1.0).unwrap(),
        };
        assert_eq!(graph.len(), expected.len());
        assert!(graph.edges().eq(expected.edges()));
    }
}

#[cfg(feature = "cli")]
#[test]
fn lower_reader_packs_a_sparse_matrix_after_a_dense_prefix() {
    use crate::distances::LowerTriangle;

    let dense = "1 ".repeat(512);
    let absent = "inf ".repeat(128 * 127 / 2 - 513);
    let gap = format!("#{}\n", "x".repeat(2 << 20));
    let text = format!("{dense}{absent}\n{gap}");
    let file = TempFile::new("sorted.lower", &format!("{text}-0"));
    let LowerInput::Packed(matrix) = read_lower(file.path(), 4, Some(1.0)).unwrap() else {
        panic!("expected packed input");
    };
    assert_eq!(matrix.num_edges(), 513);
    assert_eq!(matrix.get(127, 126).to_bits(), 0);
    for tail in ["-1", "NaN", "bad", "-1 0"] {
        let file = TempFile::new("sorted_bad.lower", &format!("{text}{tail}"));
        let full = read_lower_distance_matrix(file.path(), 1).unwrap_err();
        let packed = read_lower(file.path(), 4, Some(1.0)).err().unwrap();
        assert_eq!(packed.to_string(), full.to_string());
    }
}

#[cfg(feature = "cli")]
#[test]
fn lower_rows_keep_partial_rows_and_defer_weight_errors() {
    for length in [MIN_PARALLEL_BYTES / 2, 2 << 20] {
        let gap = format!("#{}\n", "x".repeat(length));
        let text = format!("2 1\n{gap}-0 3\n{gap}4 5 6 7 8 9");
        let file = TempFile::new("rows.lower", &text);
        for workers in [1, 4] {
            let mut rows = Vec::new();
            let n = read_lower_rows(file.path(), workers, |row| {
                rows.push(row.to_vec());
                row.fill(f64::NAN);
            })
            .unwrap();
            assert_eq!(n, 5);
            assert_eq!(
                rows,
                [
                    vec![2.0],
                    vec![1.0, 0.0],
                    vec![3.0, 4.0, 5.0],
                    vec![6.0, 7.0, 8.0, 9.0]
                ]
            );
            assert!(rows[1][1].is_sign_positive());
        }
        for tail in ["bad", "1 2", "3", "9 1 5 -1"] {
            let file = TempFile::new("rows_bad.lower", &format!("3 NaN\n{gap}{gap}{tail}"));
            let error = read_lower_rows(file.path(), 4, |_| {}).unwrap_err();
            let expected = read_lower_distance_matrix(file.path(), 1).unwrap_err();
            assert_eq!(error.to_string(), expected.to_string());
        }
    }
}

#[test]
fn matrix_readers_report_the_first_bad_line_after_a_large_comment() {
    let mut text = format!("#{}\n", "x".repeat(2 << 20));
    text.push_str("1 2 3\r\n2 3 bad\n0 x 1\n");
    let file = TempFile::new("window_error.txt", &text);
    for workers in [1, 4] {
        let lower = read_lower_distance_matrix(file.path(), workers).unwrap_err();
        let sparse = read_sparse_matrix(file.path(), workers).unwrap_err();
        for error in [lower, sparse] {
            assert!(error.to_string().ends_with(":3: not a number: \"bad\""));
        }
    }
}
