use crate::{DistanceMatrix, SparseDistanceMatrix};

use super::*;

fn edges_of(m: &SparseDistanceMatrix) -> Vec<(usize, usize, f64)> {
    m.edges().collect()
}

fn check_invariants(r: &CollapsedRips) {
    let c = &r.certificate;
    assert_eq!(c.algorithm_version(), 1);
    assert_eq!(
        c.input_edge_count(),
        c.output_edge_count() + c.steps().len()
    );
    assert_eq!(r.stats.input_edges, c.input_edge_count());
    assert_eq!(r.stats.output_edges, c.output_edge_count());
    assert_eq!(r.stats.removed_edges, c.steps().len());
    assert_eq!(r.stats.output_edges, r.matrix.num_edges());
    assert_eq!(
        r.stats.witness_segments,
        c.steps().iter().map(|s| s.witnesses().len()).sum::<usize>()
    );
    assert!(r.stats.epochs >= 1);
    for s in c.steps() {
        assert!(s.edge().0 < s.edge().1);
        assert!(s.pass() >= 1);
        assert!(s.pass() < r.stats.epochs, "final pass removes nothing");
        assert!(!s.witnesses().is_empty());
        assert_eq!(s.witnesses()[0].0, s.value());
        for w in s.witnesses().windows(2) {
            assert!(w[0].0 < w[1].0);
        }
        assert!(s.witnesses().iter().all(|&(_, w)| w < c.vertex_count()));
    }
}

// Complete graph on 6 vertices with ties, a zero edge, and two entries
// above the enclosing radius.
fn tie_heavy_condensed() -> Vec<f64> {
    vec![
        0.0, // 1-0
        1.0, 1.0, // 2-*
        2.0, 2.0, 1.0, // 3-*
        3.0, 1.0, 2.0, 2.0, // 4-*
        1.0, 3.0, 2.0, 1.0, 2.0, // 5-*
    ]
}

#[test]
fn triangle_collapses_the_first_scheduled_edge() {
    let d = DistanceMatrix::from_condensed(vec![1.0, 1.0, 1.0]).unwrap();
    let r = collapse_dense(&d, None).unwrap();
    check_invariants(&r);
    let steps = r.certificate.steps();
    assert_eq!(steps.len(), 1);
    assert_eq!(steps[0].edge(), (0, 1));
    assert_eq!(steps[0].value(), 1.0);
    assert_eq!(steps[0].pass(), 1);
    assert_eq!(steps[0].witnesses(), &[(1.0, 2)]);
    assert_eq!(edges_of(&r.matrix), vec![(0, 2, 1.0), (1, 2, 1.0)]);
    assert_eq!(r.certificate.terminal_level(), 1.0);
    assert_eq!(r.stats.epochs, 2);
}

#[test]
fn chordless_four_cycle_survives() {
    let m = SparseDistanceMatrix::from_triplets(
        4,
        &[(0, 1, 1.0), (1, 2, 1.0), (2, 3, 1.0), (0, 3, 1.0)],
    )
    .unwrap();
    let r = collapse_sparse(&m, None).unwrap();
    check_invariants(&r);
    assert!(r.certificate.steps().is_empty());
    assert_eq!(r.matrix.num_edges(), 4);
    assert_eq!(r.stats.epochs, 1);
    assert_eq!(r.stats.edge_tests, 4);
}

// Schedule order on unit K4: (0,1), (0,2), (1,2), then the three edges
// at vertex 3. (0,1) goes first with apex 2 (lowest common neighbor);
// after that removal the only common neighbor of each remaining pair in
// {0,1,2} is 3, so (0,2) and (1,2) fall with apex 3 and the star at 3
// has no removable edge.
#[test]
fn k4_collapses_to_a_spanning_star() {
    let d = DistanceMatrix::from_condensed(vec![1.0; 6]).unwrap();
    let r = collapse_dense(&d, None).unwrap();
    check_invariants(&r);
    let removed: Vec<_> = r.certificate.steps().iter().map(|s| s.edge()).collect();
    assert_eq!(removed, vec![(0, 1), (0, 2), (1, 2)]);
    let witnesses: Vec<_> = r
        .certificate
        .steps()
        .iter()
        .map(|s| s.witnesses().to_vec())
        .collect();
    assert_eq!(
        witnesses,
        vec![vec![(1.0, 2)], vec![(1.0, 3)], vec![(1.0, 3)]]
    );
    assert!(r.certificate.steps().iter().all(|s| s.pass() == 1));
    assert_eq!(
        edges_of(&r.matrix),
        vec![(0, 3, 1.0), (1, 3, 1.0), (2, 3, 1.0)]
    );
    assert_eq!(r.stats.epochs, 2);
}

#[test]
fn isolated_edge_survives() {
    let m = SparseDistanceMatrix::from_triplets(
        5,
        &[(0, 1, 1.0), (0, 2, 1.0), (1, 2, 1.0), (3, 4, 1.0)],
    )
    .unwrap();
    let r = collapse_sparse(&m, None).unwrap();
    check_invariants(&r);
    let removed: Vec<_> = r.certificate.steps().iter().map(|s| s.edge()).collect();
    assert_eq!(removed, vec![(0, 1)]);
    assert!(edges_of(&r.matrix).contains(&(3, 4, 1.0)));
}

#[test]
fn threshold_drops_edges_before_collapse() {
    let d = DistanceMatrix::from_condensed(vec![1.0, 1.0, 5.0]).unwrap();
    let r = collapse_dense(&d, Some(2.0)).unwrap();
    check_invariants(&r);
    assert_eq!(r.certificate.requested_threshold(), Some(2.0));
    assert_eq!(r.certificate.terminal_level(), 2.0);
    assert_eq!(r.certificate.input_edge_count(), 2);
    assert!(r.certificate.steps().is_empty());
    assert_eq!(edges_of(&r.matrix), vec![(0, 1, 1.0), (0, 2, 1.0)]);
    assert_eq!(r.stats.epochs, 1);
}

#[test]
fn infinite_dense_entries_are_absent_edges() {
    let d = DistanceMatrix::from_condensed(vec![1.0, 1.0, f64::INFINITY]).unwrap();
    let r = collapse_dense(&d, Some(f64::INFINITY)).unwrap();
    check_invariants(&r);
    assert_eq!(r.certificate.input_edge_count(), 2);
    assert_eq!(r.certificate.terminal_level(), 1.0);
    assert!(r.certificate.steps().is_empty());
}

#[test]
fn reruns_are_identical() {
    let d = DistanceMatrix::from_condensed(tie_heavy_condensed()).unwrap();
    let a = collapse_dense(&d, None).unwrap();
    let b = collapse_dense(&d, None).unwrap();
    assert_eq!(a.certificate, b.certificate);
    assert_eq!(a.stats, b.stats);
    assert_eq!(edges_of(&a.matrix), edges_of(&b.matrix));
    assert!(a.stats.removed_edges > 0);
    check_invariants(&a);
}

#[test]
fn dense_and_sparse_agree() {
    let condensed = tie_heavy_condensed();
    let d = DistanceMatrix::from_condensed(condensed.clone()).unwrap();
    let mut triplets = Vec::new();
    let mut k = 0;
    for i in 1..6 {
        for j in 0..i {
            triplets.push((i, j, condensed[k]));
            k += 1;
        }
    }
    let s = SparseDistanceMatrix::from_triplets(6, &triplets).unwrap();
    let rd = collapse_dense(&d, Some(2.0)).unwrap();
    let rs = collapse_sparse(&s, Some(2.0)).unwrap();
    check_invariants(&rd);
    assert_eq!(rd.certificate, rs.certificate);
    assert_eq!(rd.stats, rs.stats);
    assert_eq!(edges_of(&rd.matrix), edges_of(&rs.matrix));
    assert!(rd.stats.removed_edges > 0);
}

#[test]
fn stats_match_the_certificate() {
    let d = DistanceMatrix::from_condensed(vec![1.0; 6]).unwrap();
    let r = collapse_dense(&d, None).unwrap();
    check_invariants(&r);
    assert_eq!(r.stats.input_edges, 6);
    assert_eq!(r.stats.output_edges, 3);
    assert_eq!(r.stats.removed_edges, 3);
    assert_eq!(r.stats.epochs, 2);
    // Every edge is tested once in pass 1. The three survivors are last
    // dirtied before their own pass-1 tests, so pass 2 retests nothing.
    assert_eq!(r.stats.edge_tests, 6);
    assert_eq!(r.stats.witness_segments, 3);
    assert_eq!(r.stats.max_common_neighborhood, 2);
}

#[test]
fn empty_inputs_yield_empty_certificates() {
    let d0 = DistanceMatrix::from_points(&[]).unwrap();
    let d1 = DistanceMatrix::from_condensed(vec![]).unwrap();
    let s0 = SparseDistanceMatrix::from_triplets(0, &[]).unwrap();
    for r in [
        collapse_dense(&d0, None).unwrap(),
        collapse_dense(&d1, None).unwrap(),
        collapse_sparse(&s0, None).unwrap(),
    ] {
        check_invariants(&r);
        assert_eq!(r.certificate.input_edge_count(), 0);
        assert_eq!(r.certificate.terminal_level(), 0.0);
        assert!(r.certificate.steps().is_empty());
        assert_eq!(r.stats.epochs, 1);
        assert_eq!(r.stats.edge_tests, 0);
    }
}

#[test]
fn invalid_thresholds_are_rejected() {
    let d = DistanceMatrix::from_condensed(vec![1.0]).unwrap();
    assert!(collapse_dense(&d, Some(-1.0)).is_err());
    assert!(collapse_dense(&d, Some(f64::NAN)).is_err());
}

#[test]
fn witness_changes_at_the_first_failing_birth() {
    use super::domination::{Scratch, mark_dirty, test_edge};
    use super::preparation::prepare;

    for n in [11, 192] {
        let mut edges = vec![(0, 1, 1.0)];
        let births = [4.0, 3.0, 2.0, 1.0, 1.0, 2.0, 3.0, 5.0, 6.0];
        for (x, birth) in (2..).zip(births) {
            edges.extend([(0, x, birth), (1, x, birth)]);
        }
        edges.extend([
            (5, 6, 1.0),
            (4, 5, 2.0),
            (4, 6, 2.0),
            (4, 7, 2.0),
            (5, 7, 2.0),
            (6, 7, 2.0),
            (3, 4, 3.0),
            (3, 6, 3.0),
            (5, 8, 3.0),
            (6, 8, 3.0),
            (2, 7, 4.0),
            (3, 7, 4.0),
            (7, 8, 4.0),
            (2, 5, 5.0),
            (3, 5, 5.0),
            (5, 9, 5.0),
            (5, 10, 6.0),
        ]);
        // Extra neighbors change the row lengths without entering the intersection.
        for x in 11..n {
            edges.extend([(0, x, 1.0), (5, x, 1.0)]);
        }
        let input = SparseDistanceMatrix::from_triplets(n, &edges).unwrap();
        let graph = prepare(&input, None).unwrap();
        let mut scratch = Scratch::default();
        let segments = test_edge(&graph.adj, 0, 1, 1.0, graph.run.terminal, &mut scratch);
        // Vertex 4 dominates at level 2, but vertex 5 still works. At level 3,
        // vertex 8 prevents vertex 4 from replacing it. Vertex 5 returns at 5.
        assert_eq!(segments, Some(vec![(1.0, 5), (3.0, 6), (4.0, 7), (5.0, 5)]));
        assert_eq!(scratch.cands.len(), births.len());
        let mut dirty = vec![false; graph.edges.len()];
        assert!(mark_dirty(&graph.adj, &mut dirty, 0, 1, &mut scratch));
        for (edge, marked) in graph.edges.iter().zip(dirty) {
            assert_eq!(marked, edge.v <= 10, "edge ({}, {})", edge.u, edge.v);
        }
    }
}

#[test]
fn collapse_retests_survivors_at_both_marking_limits() {
    for n in [64, 65] {
        let m = n * (n - 1) / 2;
        let input = DistanceMatrix::from_condensed(vec![1.0; m]).unwrap();
        let stats = collapse_dense(&input, None).unwrap().stats;
        assert_eq!(stats.output_edges, n - 1);
        assert_eq!(stats.max_common_neighborhood, n - 2);
        assert_eq!(stats.edge_tests, m + if n == 65 { n - 1 } else { 0 });
    }

    for degree in [128, 129] {
        let leaves = degree - 2;
        let mut edges = vec![(0, 1, 1.0), (0, 2, 1.0), (1, 2, 1.0)];
        for x in 3..3 + leaves {
            edges.extend([(0, x, 1.0), (1, x + leaves, 1.0)]);
        }
        let input = SparseDistanceMatrix::from_triplets(3 + 2 * leaves, &edges).unwrap();
        let stats = collapse_sparse(&input, None).unwrap().stats;
        let m = edges.len();
        assert_eq!(stats.output_edges, m - 1);
        assert_eq!(stats.max_common_neighborhood, 1);
        assert_eq!(stats.edge_tests, m + if degree == 129 { m - 1 } else { 0 });
    }
}

#[test]
fn bitmap_preserves_ties_and_defers_a_late_witness_change() {
    use super::bitmap::Bitmap;
    use super::domination::{Scratch, test_edge};
    use super::preparation::prepare;

    // At level 1, a missing matching excludes vertices 2 through 127.
    // Vertex 130 enters at level 2. Its edge to 128 decides whether the
    // first witness still works when the matching enters.
    let mut data = vec![1.0; 131 * 130 / 2];
    for x in (2..128).step_by(2) {
        data[(x + 1) * x / 2 + x] = 2.0;
    }
    data[130 * 129 / 2] = 2.0;
    for late_edge in [1.0, f64::INFINITY] {
        data[130 * 129 / 2 + 128] = late_edge;
        let input = DistanceMatrix::from_condensed(data.clone()).unwrap();
        let graph = prepare(&input, Some(2.0)).unwrap();
        let index = graph
            .edges
            .iter()
            .position(|e| (e.u, e.v) == (0, 1))
            .unwrap();
        let mut bitmap = Bitmap::new(&graph).unwrap();
        bitmap.start_pass();
        let result = bitmap.probe(&graph, index);
        if late_edge.is_finite() {
            assert_eq!(
                result,
                Some(super::bitmap::Probe {
                    common: 129,
                    apex: Some(128)
                })
            );
        } else {
            assert_eq!(result, None);
            let mut scratch = Scratch::default();
            let full = test_edge(&graph.adj, 0, 1, 1.0, 2.0, &mut scratch);
            assert_eq!(full, Some(vec![(1.0, 128), (2.0, 2)]));
        }
    }
}

#[test]
fn bitmap_and_weighted_tests_agree_on_artifact_bytes_and_all_counters() {
    use super::bitmap::Bitmap;
    use super::preparation::prepare;
    use super::wire::CollapseArtifact;

    let mut edges = Vec::new();
    for group in [0..130, 130..134] {
        for v in group.clone() {
            for u in group.start..v {
                let value = if (u + v) % 5 == 0 { 2.0 } else { 1.0 };
                edges.push((u, v, value));
            }
        }
    }
    let input = SparseDistanceMatrix::from_triplets(134, &edges).unwrap();
    let graph = prepare(&input, None).unwrap();
    let bitmap = Bitmap::new(&graph).unwrap();
    let fast = execution::run(graph, Some(bitmap)).unwrap();
    let rows = execution::run(prepare(&input, None).unwrap(), None).unwrap();
    assert_eq!(fast.stats, rows.stats);
    let actual = CollapseArtifact::from_result(&fast).unwrap();
    let expected = CollapseArtifact::from_result(&rows).unwrap();
    assert_eq!(actual.encode().unwrap(), expected.encode().unwrap());
    verify::verify_sparse_artifact(&input, None, &actual).unwrap();
}

#[test]
fn a_bitmap_removal_in_a_partial_pass_schedules_a_full_pass() {
    use super::bitmap::Bitmap;
    use super::preparation::prepare;

    let mut edges = vec![(0, 1, 1.0), (0, 2, 1.0), (0, 3, 1.0), (1, 3, 1.0)];
    // An octahedron on each of these edges keeps it from collapsing.
    for (u, v, a) in [(1, 2, 5), (0, 4, 9), (2, 4, 13)] {
        let parts = [[u, a], [v, a + 1], [a + 2, a + 3]];
        for (i, part) in parts.iter().enumerate() {
            for &x in part {
                for &y in parts[..i].iter().flatten() {
                    edges.push((x, y, 1.0));
                }
            }
        }
    }
    // Raise both degrees past the marking limit without adding triangles.
    edges.extend((17..139).map(|x| (0, x, 1.0)));
    edges.extend((139..262).map(|x| (1, x, 1.0)));
    for x in 17..56 {
        edges.extend((139..199).map(|y| (x, y, 1.0)));
    }
    let input = SparseDistanceMatrix::from_triplets(262, &edges).unwrap();
    let graph = prepare(&input, None).unwrap();
    let bitmap = Bitmap::new(&graph).unwrap();
    let fast = execution::run(graph, Some(bitmap)).unwrap();
    let rows = execution::run(prepare(&input, None).unwrap(), None).unwrap();
    assert_eq!(fast.stats, rows.stats);
    assert_eq!(fast.stats.epochs, 4);
    assert_eq!(fast.stats.edge_tests, 2 * edges.len() - 1);
    let events: Vec<_> = fast
        .certificate
        .steps()
        .iter()
        .map(|s| (s.edge(), s.pass(), s.witnesses()[0].1))
        .collect();
    assert_eq!(events, [((0, 3), 1, 1), ((0, 1), 2, 2), ((0, 2), 3, 4)]);
}
