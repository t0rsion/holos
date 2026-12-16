use holos_tda::{
    DistanceMatrix, EdgeBar, EdgeDiagram, RipsParams, SparseDistanceMatrix, rips_edge_pairs,
    rips_edge_pairs_sparse, rips_persistence, rips_persistence_sparse,
};

fn checked(dist: &DistanceMatrix, params: &RipsParams) -> EdgeDiagram {
    let rows = rips_edge_pairs(dist, params).unwrap();
    let graph = dist.to_sparse_at(f64::INFINITY).unwrap();
    let parallel = params.clone().with_threads(4);
    let sparse = rips_edge_pairs_sparse(&graph, &parallel).unwrap();
    let pair = |row: &EdgeBar| (row.bar, row.birth_edge, row.death_edge);
    assert!(rows.bars.iter().map(pair).eq(sparse.bars.iter().map(pair)));
    if params.threshold.is_some() {
        assert!(rows.edge_radius >= sparse.edge_radius);
    }

    let scalar = rips_persistence(dist, params).unwrap();
    assert_eq!(rows.bars.len(), scalar.bars.len());
    for (row, bar) in rows.bars.iter().zip(scalar.bars) {
        assert_eq!(row.bar, bar);
        let weight = |[u, v]: [usize; 2]| {
            assert!(u < v);
            dist.get(u, v)
        };
        assert_eq!(
            row.birth_edge.map(weight),
            (bar.dim > 0).then_some(bar.birth)
        );
        assert_eq!(
            row.death_edge.map(weight),
            (!bar.is_essential()).then_some(bar.death)
        );
    }
    rows
}

fn close_radius(actual: f64, expected: f64) {
    assert!(actual <= expected && actual >= expected * (1.0 - 4.0 * f64::EPSILON));
}

#[test]
fn a_cutoff_can_hide_the_filling_diagonal() {
    let dist = DistanceMatrix::from_condensed(vec![1.0, 5.0, 2.0, 4.0, 6.0, 3.0]).unwrap();
    let full = checked(&dist, &RipsParams::new(1));
    close_radius(full.edge_radius, 0.5);
    let cycle = full.bars.last().unwrap();
    assert_eq!(cycle.birth_edge, Some([0, 3]));
    assert_eq!(cycle.death_edge, Some([0, 2]));

    let below = f64::from_bits(5.0f64.to_bits() - 1);
    for cutoff in [4.0, 4.125, below, 5.0] {
        let rows = checked(&dist, &RipsParams::new(1).with_threshold(cutoff));
        close_radius(rows.edge_radius, (cutoff - 4.0).min(5.0 - cutoff));
        let last = rows.bars.last().unwrap();
        assert_eq!(last.birth_edge, cycle.birth_edge);
        assert_eq!(last.death_edge, (cutoff == 5.0).then_some([0, 2]));
    }
}

#[test]
fn h0_ignores_excluded_ties_but_keeps_the_zero_boundary() {
    let dist = DistanceMatrix::from_condensed(vec![0.25, 5.0, 5.0]).unwrap();
    let rows = checked(&dist, &RipsParams::new(0).with_threshold(3.0));
    close_radius(rows.edge_radius, 0.25);
    assert_eq!(rows.bars[0].death_edge, Some([0, 1]));

    let zero = DistanceMatrix::from_condensed(vec![-0.0]).unwrap();
    assert_eq!(checked(&zero, &RipsParams::new(0)).edge_radius, 0.0);

    let tied = checked(&dist, &RipsParams::new(0));
    assert_eq!(tied.edge_radius, 0.0);
    assert_eq!(tied.bars[1].death_edge, Some([1, 2]));
}

#[test]
fn a_zero_weight_cycle_has_a_birth_edge_but_zero_length_joins_disappear() {
    let dist = DistanceMatrix::from_condensed(vec![-0.0, 1.0, 0.0, 0.0, 1.0, 0.0]).unwrap();
    let rows = checked(&dist, &RipsParams::new(1));
    assert_eq!(rows.edge_radius, 0.0);
    assert_eq!(rows.bars.len(), 2);
    let cycle = &rows.bars[1];
    assert_eq!(cycle.birth_edge, Some([0, 1]));
    assert_eq!(cycle.death_edge, Some([1, 3]));
}

#[test]
fn tied_squares_keep_their_own_diagonals_after_sorting() {
    let mut edges = Vec::new();
    // Edge (12, 15) closes the last square before (12, 14) fills it at the same weight.
    for (i, death) in [(0, 2.0), (4, 3.0), (8, 2.0), (12, 1.0)] {
        for (u, v) in [(0, 1), (1, 2), (2, 3)] {
            edges.push((i + v, i + u, if i == 12 { 0.5 } else { 1.0 }));
        }
        edges.push((i + 3, i, 1.0));
        edges.push((i, i + 2, death));
    }
    let graph = SparseDistanceMatrix::from_triplets(17, &edges).unwrap();
    let params = RipsParams::new(1);
    let rows = rips_edge_pairs_sparse(&graph, &params).unwrap();
    let scalar = rips_persistence_sparse(&graph, &params).unwrap();
    assert!(rows.bars.iter().map(|row| row.bar).eq(scalar.bars));
    let mut cycles: Vec<_> = rows.bars.iter().filter(|r| r.bar.dim == 1).collect();
    cycles.sort_by_key(|r| r.birth_edge);
    assert_eq!(cycles.len(), 3);
    for (row, i) in cycles.into_iter().zip([0, 4, 8]) {
        assert_eq!(row.birth_edge, Some([i, i + 1]));
        assert_eq!(row.death_edge, Some([i, i + 2]));
    }
}

#[test]
fn the_last_octahedron_edge_and_first_opposite_pair_bound_h2() {
    let mut weights = Vec::new();
    for v in 1..6 {
        for u in 0..v {
            weights.push(if u / 2 == v / 2 { 2.0 } else { 1.0 });
        }
    }
    let dist = DistanceMatrix::from_condensed(weights).unwrap();
    let rows = checked(&dist, &RipsParams::new(2).with_modulus(3));
    let void = rows.bars.iter().find(|row| row.bar.dim == 2).unwrap();
    assert_eq!(void.birth_edge, Some([0, 2]));
    assert_eq!(void.death_edge, Some([4, 5]));
}

#[test]
fn projective_plane_pairs_depend_on_the_field() {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data/projective_plane.lower_distance_matrix");
    let dist = holos_tda::io::read_lower_distance_matrix(&path, 1).unwrap();
    for (modulus, count) in [(2, 2), (3, 0)] {
        let rows = checked(&dist, &RipsParams::new(2).with_modulus(modulus));
        assert_eq!(
            rows.bars.iter().filter(|row| row.bar.dim > 0).count(),
            count
        );
    }
}

#[test]
fn radius_rounds_down_at_the_cutoff_and_between_subnormal_weights() {
    let dist = DistanceMatrix::from_condensed(vec![1.0]).unwrap();
    let params = RipsParams::new(0).with_threshold(2.0f64.powi(-54));
    let expected = f64::from_bits(1.0f64.to_bits() - 1);
    assert_eq!(checked(&dist, &params).edge_radius, expected);

    for (gap, expected) in [(1, 0), (2, 1), (3, 1), (4, 2)] {
        let weights = vec![f64::from_bits(8), f64::from_bits(8 + gap), f64::INFINITY];
        let dist = DistanceMatrix::from_condensed(weights).unwrap();
        let rows = checked(&dist, &RipsParams::new(0));
        assert_eq!(rows.edge_radius.to_bits(), expected);
    }
}

#[test]
fn absent_edges_and_isolated_vertices_do_not_restrict_weights() {
    for n in 0..=3 {
        let graph = SparseDistanceMatrix::from_triplets(n, &[]).unwrap();
        let rows = rips_edge_pairs_sparse(&graph, &RipsParams::default()).unwrap();
        assert_eq!(rows.edge_radius, f64::INFINITY);
        assert_eq!(rows.bars.len(), n);
        assert!(
            rows.bars
                .iter()
                .all(|r| r.birth_edge.is_none() && r.death_edge.is_none())
        );
    }
}

#[test]
fn dense_h0_stops_at_the_last_join_even_with_disconnected_components() {
    let mut weights = vec![1.0, 5.0, 2.0, 5.0, 5.0, 3.0];
    weights.extend([f64::INFINITY; 4]);
    let dist = DistanceMatrix::from_condensed(weights).unwrap();
    let rows = rips_edge_pairs(&dist, &RipsParams::new(0)).unwrap();
    assert_eq!(rows.edge_radius, 0.5);
    assert_eq!(rows.bars[2].death_edge, Some([2, 3]));
    assert_eq!(
        rows.bars
            .iter()
            .filter(|row| row.bar.is_essential())
            .count(),
        2
    );
}

#[test]
fn ties_after_the_cone_do_not_force_rank_refinement() {
    let dist = DistanceMatrix::from_condensed(vec![1.0, 1.125, 1.75, 1.25, 1.75, 1.5]).unwrap();
    let rows = rips_edge_pairs(&dist, &RipsParams::new(2)).unwrap();
    assert_eq!(rows.edge_radius, 0.0625);
    assert_eq!(rows.bars.len(), 4);
}

fn two_stars() -> DistanceMatrix {
    let mut weights = Vec::new();
    for v in 1..40 {
        for u in 0..v {
            let parent = if v < 20 { 0 } else { 1 };
            let w = if u == parent { v as f64 / 64.0 } else { 2.0 };
            weights.push(w);
        }
    }
    DistanceMatrix::from_condensed(weights).unwrap()
}

#[test]
fn a_tied_tail_needs_strict_triangles_for_a_positive_radius() {
    let dist = two_stars();
    let rows = rips_edge_pairs(&dist, &RipsParams::new(1)).unwrap();
    // A pair of leaves on opposite sides has no two-edge path of shorter edges.
    assert_eq!(rows.edge_radius, 0.0);
    assert_eq!(rows.bars.len(), 40);
}

fn loop_with_tied_tail(last: f64) -> DistanceMatrix {
    let mut weights = vec![300.0; 40 * 39 / 2];
    let mut set = |u: usize, v: usize, weight| weights[v * (v - 1) / 2 + u] = weight;
    for v in 1..=38 {
        set(0, v, 2.0 * v as f64);
    }
    for v in 4..=38 {
        set(1, v, 200.0);
    }
    set(1, 39, 78.0);
    set(1, 2, 80.0);
    set(2, 3, 82.0);
    set(0, 2, 100.0);
    set(2, 39, 200.0);
    set(1, 3, last);
    DistanceMatrix::from_condensed(weights).unwrap()
}

#[test]
fn moving_the_cone_can_change_the_bound_without_changing_pairs() {
    let params = RipsParams::new(1);
    let initial = checked(&loop_with_tied_tail(300.0), &params);
    assert_eq!(initial.edge_radius, 1.0);
    let cycle = initial.bars.last().unwrap();
    assert_eq!(cycle.birth_edge, Some([2, 3]));
    assert_eq!(cycle.death_edge, Some([0, 2]));

    // A lower cone changes the solver route. The same edges still control H1.
    let moved = checked(&loop_with_tied_tail(299.75), &params);
    assert_eq!(initial.bars, moved.bars);
    assert_eq!(moved.edge_radius, 0.0);
}

#[test]
fn a_cone_can_move_above_the_cutoff_after_the_last_endpoint() {
    let path = |diagonal, a, b| {
        DistanceMatrix::from_condensed(vec![1.0, diagonal, 2.0, a, b, 3.0]).unwrap()
    };
    let base = path(4.0, 6.0, 6.0);
    assert_eq!(base.enclosing_radius(), 4.0);
    let moved = path(4.25, 5.75, 6.25);
    assert_eq!(moved.enclosing_radius(), 4.25);
    for dim in 0..=2 {
        for t in [4.0, 6.0, f64::INFINITY] {
            let params = RipsParams::new(dim).with_threshold(t);
            let rows = checked(&base, &params);
            assert_eq!(rows.edge_radius, 0.5);
            assert_eq!(rows.bars, checked(&moved, &params).bars);
        }
    }
}

#[test]
fn an_endpoint_at_the_cone_still_needs_cutoff_slack() {
    let square = DistanceMatrix::from_condensed(vec![1.0, 5.0, 2.0, 4.0, 6.0, 3.0]).unwrap();
    assert_eq!(square.enclosing_radius(), 5.0);
    for (t, expected) in [(5.0, 0.0), (5.125, 0.125), (6.0, 0.5)] {
        let rows = checked(&square, &RipsParams::new(1).with_threshold(t));
        assert_eq!(rows.bars.last().unwrap().death_edge, Some([0, 2]));
        assert_eq!(rows.edge_radius, expected);
    }
}

#[test]
fn a_tied_tail_at_the_cutoff_can_move_in_both_directions() {
    let base = loop_with_tied_tail(300.0);
    let mut weights = Vec::new();
    for v in 1..base.len() {
        for u in 0..v {
            let w = base.get(u, v);
            weights.push(match (u, v) {
                (4, 5) => w + 0.25,
                (6, 7) => w - 0.25,
                _ => w,
            });
        }
    }
    let moved = DistanceMatrix::from_condensed(weights).unwrap();
    for t in [300.0, 300.125, f64::INFINITY] {
        let params = RipsParams::new(1).with_threshold(t).with_modulus(3);
        let rows = checked(&base, &params);
        assert_eq!(rows.edge_radius, 1.0);
        assert_eq!(rows.bars, checked(&moved, &params).bars);
    }
}

#[test]
fn the_trial_cutoff_is_not_an_edge_weight() {
    let base = loop_with_tied_tail(300.0);
    let mut weights = Vec::new();
    for v in 1..base.len() {
        for u in 0..v {
            weights.push(match (u, v) {
                (0, 2) => 90.0,
                (4, 5) => 100.25,
                _ => base.get(u, v),
            });
        }
    }
    let dist = DistanceMatrix::from_condensed(weights).unwrap();
    assert_eq!(dist.enclosing_radius(), 300.0);
    let rows = checked(&dist, &RipsParams::new(1));
    assert_eq!(rows.edge_radius, 1.0);
    assert_eq!(rows.bars.last().unwrap().bar.death, 90.0);
}

#[test]
fn absent_pairs_and_signed_zero_keep_their_meaning() {
    let zero = DistanceMatrix::from_condensed(vec![-0.0]).unwrap();
    let absent = DistanceMatrix::from_condensed(vec![f64::INFINITY; 3]).unwrap();
    let singleton = DistanceMatrix::from_condensed(vec![]).unwrap();
    for dim in 0..=2 {
        for t in [-0.0, f64::INFINITY] {
            let params = RipsParams::new(dim).with_threshold(t);
            assert_eq!(checked(&zero, &params).edge_radius.to_bits(), 0);
            assert_eq!(checked(&absent, &params).edge_radius, f64::INFINITY);
            assert_eq!(checked(&singleton, &params).edge_radius, f64::INFINITY);
        }
        for t in [-1.0, f64::NEG_INFINITY, f64::NAN] {
            assert!(rips_edge_pairs(&singleton, &RipsParams::new(dim).with_threshold(t)).is_err());
        }
        assert!(rips_edge_pairs(&singleton, &RipsParams::new(dim).with_modulus(4)).is_err());
    }
}

#[test]
fn an_infinite_cone_does_not_discard_a_surviving_cycle() {
    let inf = f64::INFINITY;
    let dist = DistanceMatrix::from_condensed(vec![1.0, inf, 2.0, 3.25, inf, 3.0]).unwrap();
    assert_eq!(dist.enclosing_radius(), inf);
    for t in [3.125, inf] {
        let rows = checked(&dist, &RipsParams::new(1).with_threshold(t));
        assert_eq!(rows.edge_radius, 0.125);
        let cycle = rows.bars.iter().find(|b| b.bar.dim == 1);
        assert_eq!(cycle.is_some(), t.is_infinite());
        if let Some(row) = cycle {
            assert!(row.bar.is_essential());
            assert_eq!(row.birth_edge, Some([0, 3]));
        }
    }
}

#[test]
fn the_next_diagonal_can_replace_the_cone_edge() {
    let params = RipsParams::new(1).with_threshold(6.0);
    let death = |a, b| {
        let dist = DistanceMatrix::from_condensed(vec![1.0, a, 2.0, 4.0, b, 3.0]).unwrap();
        let rows = checked(&dist, &params);
        (rows.edge_radius, rows.bars.last().unwrap().death_edge)
    };
    assert_eq!(death(5.0, 5.25), (0.125, Some([0, 2])));
    assert_eq!(death(5.0625, 5.1875).1, Some([0, 2]));
    assert_eq!(death(5.125, 5.125), (0.0, Some([1, 3])));
    assert_eq!(death(5.1875, 5.0625).1, Some([1, 3]));
}

#[test]
fn a_disconnected_cutoff_keeps_the_first_excluded_edge_in_the_bound() {
    let dist = DistanceMatrix::from_condensed(vec![1.0, 3.125, 4.0]).unwrap();
    let rows = checked(&dist, &RipsParams::new(0).with_threshold(3.0));
    assert_eq!(rows.edge_radius, 0.125);
    assert_eq!(rows.bars.iter().filter(|r| r.bar.is_essential()).count(), 2);
}
