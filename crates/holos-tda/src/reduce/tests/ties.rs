use super::*;

fn edge(engine: &Engine<'_, Fp, SparseDistanceMatrix>, [u, v]: [usize; 2]) -> Simplex {
    Simplex {
        diameter: engine.dist.get(u, v),
        index: engine.bt.get(v, 2) + u as u64,
    }
}

#[test]
fn a_tie_changes_which_cycle_edge_pairs_with_the_triangle() {
    // These disjoint copies let the prefilter use two workers.
    const COPIES: usize = 128;
    for tied in [false, true] {
        let mut edges = Vec::new();
        let mut kept = Vec::new();
        for i in 0..COPIES {
            let a = 5 * i;
            let d = (a + 5) as f64;
            let below = f64::from_bits(d.to_bits() - 1);
            // Both closing edges lie in one triangle. At a tie the edge
            // with the smaller index is its latest facet.
            edges.extend([
                (a, a + 2, d - 4.0),
                (a + 1, a + 3, d - 3.0),
                (a + 3, a + 4, d - 2.0),
                (a + 2, a + 4, d - 1.0),
                (a + 1, a + 2, d),
                (a, a + 1, if tied { d } else { below }),
            ]);
            kept.push(if tied { [a + 1, a + 2] } else { [a, a + 1] });
        }
        let graph = SparseDistanceMatrix::from_triplets(5 * COPIES, &edges).unwrap();
        for threads in [1, 2] {
            let params = RipsParams::new(1).with_modulus(5).with_threads(threads);
            let mut engine = Engine::new(&graph, &params, Fp::new(5)).unwrap();
            let expected: Vec<_> = kept.iter().rev().map(|&e| edge(&engine, e)).collect();
            let (columns, _) = engine.dim0_pairs(&mut Diagram::default(), None, false);
            assert_eq!(columns, expected, "tied={tied}, threads={threads}");
        }
    }
}

fn compare_tied_attempt<'v>(
    engine: &Engine<'_, Fp, SparseDistanceMatrix>,
    column: Simplex,
    owner: impl Fn(u64) -> Option<(u64, Simplex, &'v [Entry])>,
) -> (Option<Bits>, Vec<Bits>) {
    let edges = engine.sorted_edge_keys();
    let full = Band {
        dim: 1,
        through: engine.effective_threshold,
    };
    let mut work = ColumnScratch::default();
    let heap = engine.reduce_through(column, full, &mut work, |i| owner(i).is_some(), &owner);
    let expected = (heap.map(bits), term_bits(engine.column_terms(&mut work)));
    let swept = engine.sweep_tail(&edges, column, -1.0, &mut work, owner);
    let actual = (swept.map(bits), term_bits(engine.column_terms(&mut work)));
    assert_eq!(actual, expected);
    actual
}

fn check_unowned(
    dist: &SparseDistanceMatrix,
    use_apparent_pairs: bool,
    leading: [usize; 2],
    pivot: Option<([usize; 3], u64)>,
    terms: &[([usize; 2], u64)],
) {
    let params = RipsParams {
        modulus: 5,
        threshold: Some(3.0),
        use_apparent_pairs,
        use_emergent_pairs: false,
        ..RipsParams::new(1)
    };
    let engine = Engine::new(dist, &params, Fp::new(5)).unwrap();
    let actual = compare_tied_attempt(&engine, edge(&engine, leading), |_| None);
    let expected_pivot = pivot.map(|([a, b, c], coeff)| {
        let index = engine.bt.get(c, 3) + engine.bt.get(b, 2) + a as u64;
        bits(engine.ops.pack(3.0, index, coeff))
    });
    let expected_terms: Vec<_> = terms
        .iter()
        .map(|&(vertices, coeff)| {
            let term = edge(&engine, vertices);
            bits(engine.ops.pack(term.diameter, term.index, coeff))
        })
        .collect();
    assert_eq!(actual, (expected_pivot, expected_terms));
}

fn interleaved_triangles() -> SparseDistanceMatrix {
    SparseDistanceMatrix::from_triplets(
        4,
        &[
            (0, 2, 1.0),
            (0, 3, 3.0),
            (1, 2, 3.0),
            (1, 3, 1.0),
            (2, 3, 1.0),
        ],
    )
    .unwrap()
}

#[test]
fn tied_triangles_use_global_index_order() {
    let dist = interleaved_triangles();
    // Edge (0, 3) precedes (1, 2), but its triangle has the smaller index.
    check_unowned(&dist, false, [2, 3], Some(([1, 2, 3], 1)), &[]);
    check_unowned(&dist, true, [2, 3], None, &[([0, 3], 1), ([1, 2], 4)]);
}

#[test]
fn a_tied_row_can_fold_a_registered_owner_and_its_terms() {
    let dist = interleaved_triangles();
    let params = RipsParams {
        modulus: 5,
        use_apparent_pairs: false,
        use_emergent_pairs: false,
        ..RipsParams::new(1)
    };
    let engine = Engine::new(&dist, &params, Fp::new(5)).unwrap();
    let column = edge(&engine, [2, 3]);
    let owner_edge = edge(&engine, [1, 3]);
    let tail_edge = edge(&engine, [0, 2]);
    let tail = [engine.ops.pack(tail_edge.diameter, tail_edge.index, 2)];
    // The reducer has coefficient -1 on (1, 2, 3) and +2 on (0, 2, 3).
    let owner = |index| (index == 3).then_some((4, owner_edge, tail.as_slice()));
    let (pivot, terms) = compare_tied_attempt(&engine, column, owner);
    assert_eq!(pivot, Some(bits(engine.ops.pack(3.0, 2, 3))));
    assert_eq!(
        terms,
        [
            bits(engine.ops.pack(owner_edge.diameter, owner_edge.index, 1)),
            bits(tail[0]),
        ]
    );
}

#[test]
fn the_apparent_facet_uses_the_first_geometric_cofacet() {
    let dist =
        SparseDistanceMatrix::from_triplets(3, &[(0, 1, 3.0), (0, 2, 1.0), (1, 2, 3.0)]).unwrap();
    // Both tied edges find the row. Only (0, 1) is its latest facet.
    check_unowned(&dist, false, [0, 2], Some(([0, 1, 2], 4)), &[]);
    check_unowned(&dist, true, [0, 2], None, &[([0, 1], 1)]);

    let dist = SparseDistanceMatrix::from_triplets(
        6,
        &[
            (0, 1, 3.0),
            (0, 2, 1.0),
            (0, 3, 1.0),
            (1, 2, 1.0),
            (1, 3, 1.0),
            (4, 5, 3.0),
        ],
    )
    .unwrap();
    // The first cofacet of (0, 1) is (0, 1, 3), where the coefficient is zero.
    check_unowned(&dist, true, [0, 2], Some(([0, 1, 2], 4)), &[]);
}

#[test]
fn a_fold_exposes_lower_rows_in_a_large_tied_group() {
    for lower in [63, 64] {
        let upper = lower + 1;
        let mut edges = vec![
            (lower, 66, 1.0),
            (lower, 67, 1.0),
            (upper, 66, 1.0),
            (upper, 67, 1.0),
            (66, 67, 3.0),
        ];
        // A disconnected clique makes the tied group larger than the vertex count.
        for v in 1..13 {
            edges.extend((0..v).map(|u| (u, v, 3.0)));
        }
        let dist = SparseDistanceMatrix::from_triplets(68, &edges).unwrap();
        // The fold makes the lower row nonzero, in the same word or the preceding one.
        check_unowned(
            &dist,
            true,
            [upper, 66],
            Some(([lower, 66, 67], 4)),
            &[([66, 67], 4)],
        );
    }
}

#[test]
fn large_ties_charge_one_more_matrix_per_worker() {
    let graph = wheel_with_spokes(false, |i| 1.5 + (i / 2) as f64 / 64.0);
    check_sweep_limit(&graph, Z2, 3, 41, 62);
    check_sweep_limit(&graph, Fp::new(3), 2, 62, 82);
}

fn check_sweep_limit(
    graph: &DistanceMatrix,
    ops: impl Coeffs + Sync,
    limit: usize,
    short: usize,
    large_tie: usize,
) {
    // The 80 wheel edges and 43 chords fit six 41-word matrices.
    let params = RipsParams {
        modulus: ops.modulus(),
        threads: limit,
        threshold: Some(45.0),
        use_apparent_pairs: false,
        ..RipsParams::new(1)
    };
    let mut engine = Engine::new(graph, &params, ops).unwrap();
    let (columns, _) = engine.dim0_pairs(&mut Diagram::default(), None, false);
    let order = engine.edge_order.as_ref().unwrap();
    assert_eq!(engine.min_sweep_entries, Some(0));
    let slots = engine.matrix_slots(order.len());
    assert_eq!(slots, 6);
    assert_eq!(engine.sweep_threshold(order, limit), Some(0));
    assert_eq!(engine.sweep_threshold(&order[..122], limit), Some(short));
    let mut tied = order.clone();
    for key in &mut tied[..40] {
        let [u, v] = key.vertices();
        *key = EdgeKey::new(u, v, 0.0);
    }
    assert_eq!(engine.sweep_threshold(&tied, limit), Some(0));
    let [u, v] = tied[40].vertices();
    tied[40] = EdgeKey::new(u, v, 0.0);
    assert_eq!(engine.sweep_threshold(&tied, limit), Some(large_tie));
    assert_eq!(engine.sweep_threshold(&tied[..61], 1), None);
    let actual = engine.parallel_pivot_registry(&columns, 1, limit);
    engine.edge_order = None;
    assert_eq!(actual, engine.parallel_pivot_registry(&columns, 1, 1));
}

#[test]
fn h1_keeps_all_workers_when_sweeps_do_not_fit() {
    let graph = wheel(false);
    for (dim, threads, serial, entries) in [
        (1, 3, false, 0),
        (1, 4, false, 41),
        (1, 4, true, 0),
        (2, 4, false, 41),
        (3, 4, false, 41),
        (4, 4, false, 41),
    ] {
        let params = RipsParams {
            threads,
            threshold: Some(45.0),
            use_apparent_pairs: false,
            ..RipsParams::new(dim)
        };
        let mut engine = Engine::new(&graph, &params, Z2).unwrap();
        let (_, workers) = engine.dim0_pairs(&mut Diagram::default(), None, serial);
        assert_eq!(workers, if serial { 1 } else { threads });
        assert_eq!(engine.min_sweep_entries, Some(entries));
        assert!(engine.edge_order.is_some());
    }
}

#[test]
fn sparse_h1_sweeps_count_pending_heap_entries() {
    let wheel = wheel_with_spokes(false, |i| {
        if i == 38 {
            2.25
        } else {
            1.0 + (i + 1) as f64 / 64.0
        }
    });
    let wheel_edges = |cutoff| {
        let mut edges: Vec<_> = wheel.to_sparse_at(cutoff).unwrap().edges().collect();
        // Spokes 34 and 36 contribute two copies of (34, 36, 40).
        // They cancel at 2.25 before the next nonzero pivot at 2.5.
        edges.push((34, 36, 2.25));
        edges
    };
    // After the fold at 2.25, each later chord contributes two entries.
    // One more remains at 2.5. The cutoffs are the first that cover all
    // matrices for each field. A large tie needs one extra matrix.
    for (n, tied, binary, ternary) in [(191, false, 288.0, 432.0), (190, true, 429.0, 572.0)] {
        let graph = |cutoff| {
            let mut edges = wheel_edges(cutoff);
            // A disjoint K32,32 adds 961 columns without changing the rim's pivot.
            for u in 41..73 {
                let weight = if u < 57 { 2.375 } else { 2.5 };
                for v in 73..105 {
                    let d = if tied { weight } else { edges.len() as f64 };
                    edges.push((u, v, d));
                }
            }
            SparseDistanceMatrix::from_triplets(n, &edges).unwrap()
        };
        for (delta, fits) in [(-1.0, false), (0.0, true)] {
            check_heap_sweep(&graph(binary + delta), || Z2, fits);
            check_heap_sweep(&graph(ternary + delta), || Fp::new(3), fits);
        }
    }
    let params = RipsParams {
        threads: 4,
        use_apparent_pairs: false,
        ..RipsParams::new(1)
    };
    // The signed sweeps need 62 and 82 entries. Check one on either side.
    for (p, cutoff) in [(3, 32.0), (3, 33.0), (5, 42.0), (5, 43.0)] {
        let graph = SparseDistanceMatrix::from_triplets(41, &wheel_edges(cutoff)).unwrap();
        compare_band(&graph, &params, Fp::new(p));
    }
}

fn check_heap_sweep<C: Coeffs + Sync>(
    graph: &SparseDistanceMatrix,
    field: impl Fn() -> C,
    fits: bool,
) {
    let reduce = |threads| {
        let ops = field();
        let params = RipsParams::new(1)
            .with_modulus(ops.modulus())
            .with_threads(threads);
        let mut engine = Engine::new(graph, &params, ops).unwrap();
        let (columns, workers) = engine.dim0_pairs(&mut Diagram::default(), None, false);
        assert_eq!(workers, threads);
        let rim = *columns.last().unwrap();
        assert_eq!(rim.diameter, 1.0);
        let mut work = ColumnScratch {
            coboundary: BinaryHeap::with_capacity(1024),
            ..ColumnScratch::default()
        };
        let unowned = |_| None::<(u64, Simplex, &[Entry])>;
        let pivot = engine
            .reduce_column(rim, 1, &mut work, |_| false, unowned)
            .unwrap();
        assert_eq!(pivot.diameter, 2.5);
        assert_eq!(
            work.coboundary.is_empty(),
            threads == 1 || fits,
            "n={}, threads={threads}, p={}",
            graph.len(),
            engine.ops.modulus()
        );
        if threads > 1 && fits {
            assert_eq!(work.coboundary.capacity(), 0);
            let actual = engine.parallel_pivot_registry(&columns, 1, workers);
            engine.min_sweep_entries = None;
            assert_eq!(actual, engine.parallel_pivot_registry(&columns, 1, workers));
        }
        (bits(pivot), term_bits(engine.column_terms(&mut work)))
    };
    assert_eq!(reduce(1), reduce(4));
}

#[test]
fn full_h1_bands_skip_sweeps_but_keep_the_order_for_assembly() {
    // Each K4,4 has nine independent cycles. The cliques fill the rest
    // of the graph and contribute only apparent pairs above H0.
    let mut edges = Vec::new();
    for a in (0..128).step_by(8) {
        for v in a + 4..a + 8 {
            edges.extend((a..a + 4).map(|u| (u, v, 1.0)));
        }
    }
    for a in (128..256).step_by(32) {
        for v in a + 1..a + 32 {
            edges.extend((a..v).map(|u| (u, v, 1.0)));
        }
    }
    let graph = SparseDistanceMatrix::from_triplets(256, &edges).unwrap();
    let params = RipsParams::new(3);
    let mut engine = Engine::new(&graph, &params, Z2).unwrap();
    let (columns, _) = engine.dim0_pairs(&mut Diagram::default(), None, false);
    assert_eq!(columns.len(), 16 * 9);
    let order = engine.edge_order.as_ref().unwrap();
    assert_eq!(engine.sweep_threshold(order, 1), Some(0));
    assert_eq!(engine.min_sweep_entries, None);
    let actual = crate::solver::compute(&graph, &params.with_threads(4)).unwrap();
    assert_eq!(actual.in_dim(1).count(), 16 * 9);
    assert_eq!(actual.in_dim(2).count(), 0);
    assert_eq!(actual.in_dim(3).count(), 0);
}

#[test]
fn h1_capture_keeps_pairs_and_classes_at_each_worker_count() {
    let graph = wheel(false);
    let solve = |threads| {
        let params = RipsParams {
            threads,
            threshold: Some(45.0),
            use_apparent_pairs: false,
            ..RipsParams::new(2)
        };
        let mut classes = Vec::new();
        let capture = H1Capture {
            classes: Some(&mut classes),
            keep_pairs: true,
        };
        let (diagram, pairs) = crate::solver::solve(&graph, &params, capture).unwrap();
        (diagram.bars, pairs, classes)
    };
    let serial = solve(1);
    assert!(!serial.1.pivots.is_empty());
    assert!(!serial.2.is_empty());
    assert_eq!(solve(4), serial);
}
