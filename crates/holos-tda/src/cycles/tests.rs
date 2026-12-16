use std::cell::Cell;
use std::collections::HashMap;

use proptest::prelude::*;

use super::{
    CycleDiagram, CycleTerm, HomologyCycle, rips_cycles, rips_cycles_sparse,
    rips_cycles_with_classes, rips_cycles_with_classes_sparse,
};
use crate::{
    DistanceMatrix, ExplainedDiagram, RipsParams, SparseDistanceMatrix, rips_persistence,
    rips_persistence_sparse, rips_persistence_with_classes, rips_persistence_with_classes_sparse,
};

thread_local! {
    /// Entries in the reducer store after the last finite-cycle pass on
    /// this thread. The store never shrinks, so this is its peak.
    pub(super) static STORED_ENTRIES: Cell<usize> = const { Cell::new(0) };
}

struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_f491_4f6c_dd1d)
    }

    fn unit(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// Build a matrix from `f(j, i)` for `j < i`.
fn matrix_from(n: usize, mut f: impl FnMut(usize, usize) -> f64) -> DistanceMatrix {
    let mut condensed = Vec::new();
    for i in 1..n {
        for j in 0..i {
            condensed.push(f(j, i));
        }
    }
    DistanceMatrix::from_condensed(condensed).unwrap()
}

/// Hop distance on a cycle of `n` vertices: every distance is a small
/// integer, so most edges tie.
fn cycle_metric(n: usize) -> DistanceMatrix {
    matrix_from(n, |j, i| (i - j).min(n - (i - j)) as f64)
}

fn unit_square() -> DistanceMatrix {
    let s = std::f64::consts::SQRT_2;
    DistanceMatrix::from_condensed(vec![1.0, s, 1.0, 1.0, s, 1.0]).unwrap()
}

/// Random planar points with distances rounded to integers of at least one.
fn integer_cloud(rng: &mut Rng, n: usize, scale: f64) -> DistanceMatrix {
    let points: Vec<(f64, f64)> = (0..n).map(|_| (rng.unit(), rng.unit())).collect();
    matrix_from(n, |j, i| {
        let (dx, dy) = (points[i].0 - points[j].0, points[i].1 - points[j].1);
        (dx.hypot(dy) * scale).round().max(1.0)
    })
}

fn params(modulus: u32, threshold: Option<f64>) -> RipsParams {
    let mut params = RipsParams::new(1).with_modulus(modulus);
    params.threshold = threshold;
    params
}

/// The engine's filtration order of two edges, written out from its rule:
/// smaller diameter first and, at equal diameter, larger index first.
fn order_key(dist: &DistanceMatrix, u: usize, v: usize) -> (u64, u64) {
    let index = (v * (v - 1) / 2 + u) as u64;
    (dist.get(u, v).to_bits(), u64::MAX - index)
}

fn power(mut base: u64, mut exponent: u64, p: u64) -> u64 {
    let mut result = 1;
    while exponent > 0 {
        if exponent & 1 == 1 {
            result = result * base % p;
        }
        base = base * base % p;
        exponent >>= 1;
    }
    result
}

/// True when the augmented system has a solution over Z/p. The last column
/// is the right-hand side.
fn solvable(mut rows: Vec<Vec<u64>>, p: u64) -> bool {
    let columns = rows[0].len() - 1;
    let mut done = 0;
    for column in 0..columns {
        let Some(found) = (done..rows.len()).find(|&i| rows[i][column] != 0) else {
            continue;
        };
        rows.swap(done, found);
        let inverse = power(rows[done][column], p - 2, p);
        for entry in rows[done].iter_mut() {
            *entry = *entry * inverse % p;
        }
        let pivot = rows[done].clone();
        for (i, row) in rows.iter_mut().enumerate() {
            let factor = row[column];
            if i != done && factor != 0 {
                for (entry, &lead) in row.iter_mut().zip(&pivot) {
                    *entry = (*entry + (p - factor) * lead) % p;
                }
            }
        }
        done += 1;
    }
    rows[done..].iter().all(|row| row[columns] == 0)
}

/// True when the cycle is the boundary of a chain of the triangles whose
/// diameter passes `allow`. The test builds the boundary matrix itself.
fn in_boundary_image(
    dist: &DistanceMatrix,
    p: u64,
    cycle: &HomologyCycle,
    allow: impl Fn(f64) -> bool,
) -> bool {
    let n = dist.len();
    let mut row_of = HashMap::new();
    for v in 1..n {
        for u in 0..v {
            row_of.insert((u, v), row_of.len());
        }
    }
    let mut triangles = Vec::new();
    for c in 2..n {
        for b in 1..c {
            for a in 0..b {
                let diameter = dist.get(a, b).max(dist.get(a, c)).max(dist.get(b, c));
                if diameter.is_finite() && allow(diameter) {
                    triangles.push([a, b, c]);
                }
            }
        }
    }
    let width = triangles.len() + 1;
    let mut rows = vec![vec![0u64; width]; row_of.len()];
    for (column, &[a, b, c]) in triangles.iter().enumerate() {
        rows[row_of[&(b, c)]][column] = 1;
        rows[row_of[&(a, c)]][column] = p - 1;
        rows[row_of[&(a, b)]][column] = 1;
    }
    for term in &cycle.terms {
        rows[row_of[&(term.u, term.v)]][width - 1] = term.coefficient as u64;
    }
    solvable(rows, p)
}

/// Check one cycle against the definitions, with no use of the producer.
fn check_cycle(dist: &DistanceMatrix, p: u64, threshold: f64, cycle: &HomologyCycle) {
    let n = dist.len();
    let mut boundary = vec![0u64; n];
    for term in &cycle.terms {
        assert!(term.u < term.v && term.v < n, "term {term:?}");
        assert!(term.coefficient >= 1 && (term.coefficient as u64) < p);
        let diameter = dist.get(term.u, term.v);
        assert!(diameter.is_finite() && diameter <= cycle.birth);
        boundary[term.v] = (boundary[term.v] + term.coefficient as u64) % p;
        boundary[term.u] = (boundary[term.u] + p - term.coefficient as u64) % p;
    }
    assert!(boundary.iter().all(|&x| x == 0), "boundary is not zero");
    assert!(
        cycle
            .terms
            .windows(2)
            .all(|w| (w[0].u, w[0].v) < (w[1].u, w[1].v)),
        "terms are not in ascending endpoint order"
    );

    let (u, v) = cycle.birth_edge;
    let birth = cycle.terms.iter().find(|t| (t.u, t.v) == (u, v));
    assert_eq!(birth.map(|t| t.coefficient), Some(1));
    assert_eq!(dist.get(u, v), cycle.birth);
    let latest = cycle.terms.iter().map(|t| order_key(dist, t.u, t.v)).max();
    assert_eq!(
        latest,
        Some(order_key(dist, u, v)),
        "birth edge is not latest"
    );

    if cycle.death.is_finite() {
        assert!(in_boundary_image(dist, p, cycle, |d| d <= cycle.death));
        assert!(!in_boundary_image(dist, p, cycle, |d| d < cycle.death));
    } else {
        assert!(!in_boundary_image(dist, p, cycle, |d| d <= threshold));
    }
}

fn check_diagram(dist: &DistanceMatrix, got: &CycleDiagram, p: u64, threshold: f64) {
    assert_eq!(got.cycles.len(), got.diagram.in_dim(1).count());
    for (bar, cycle) in got.diagram.in_dim(1).zip(&got.cycles) {
        assert_eq!(bar.birth.to_bits(), cycle.birth.to_bits());
        assert_eq!(bar.death.to_bits(), cycle.death.to_bits());
        check_cycle(dist, p, threshold, cycle);
    }
    let mut edges: Vec<_> = got.cycles.iter().map(|c| c.birth_edge).collect();
    edges.sort_unstable();
    edges.dedup();
    assert_eq!(edges.len(), got.cycles.len(), "birth edges repeat");
}

/// Run the dense path and check bars and cycles.
fn check_dense(dist: &DistanceMatrix, modulus: u32, threshold: Option<f64>) {
    let params = params(modulus, threshold);
    let got = rips_cycles(dist, &params).unwrap();
    let want = rips_persistence(dist, &params).unwrap();
    assert_eq!(
        got.diagram.bars, want.bars,
        "bars differ at modulus {modulus}"
    );
    let limit = threshold.unwrap_or_else(|| dist.enclosing_radius());
    check_diagram(dist, &got, modulus as u64, limit);
}

#[test]
fn unit_square_cycles() {
    let square = unit_square();
    for modulus in [2, 3, 5, 32749] {
        let finite = rips_cycles(&square, &params(modulus, None)).unwrap();
        assert_eq!(finite.cycles.len(), 1);
        let cycle = &finite.cycles[0];
        assert_eq!((cycle.birth, cycle.death), (1.0, std::f64::consts::SQRT_2));
        // Four edges tie at 1. The larger index is earlier, so edge (0, 1)
        // is the latest and closes the cycle.
        assert_eq!(cycle.birth_edge, (0, 1));
        check_dense(&square, modulus, None);

        let essential = rips_cycles(&square, &params(modulus, Some(1.0))).unwrap();
        assert_eq!(essential.cycles.len(), 1);
        assert_eq!(essential.cycles[0].death, f64::INFINITY);
        assert_eq!(
            essential.cycles[0].terms,
            vec![
                CycleTerm {
                    u: 0,
                    v: 1,
                    coefficient: 1,
                },
                CycleTerm {
                    u: 0,
                    v: 3,
                    coefficient: modulus - 1,
                },
                CycleTerm {
                    u: 1,
                    v: 2,
                    coefficient: 1,
                },
                CycleTerm {
                    u: 2,
                    v: 3,
                    coefficient: 1,
                },
            ]
        );
        check_dense(&square, modulus, Some(1.0));
    }
}

#[test]
fn combined_dense_witnesses_match_separate_solves() {
    let square = unit_square();
    for modulus in [2, 3] {
        for threshold in [None, Some(1.0)] {
            let params = params(modulus, threshold);
            check_combined_witnesses(
                rips_cycles_with_classes(&square, &params).unwrap(),
                rips_cycles(&square, &params).unwrap(),
                rips_persistence_with_classes(&square, &params).unwrap(),
            );
        }
    }
}

#[test]
fn combined_sparse_witnesses_have_separate_bases_for_equal_intervals() {
    let edges = [
        (0, 4),
        (4, 5),
        (5, 6),
        (0, 6),
        (1, 2),
        (2, 3),
        (3, 7),
        (1, 7),
    ]
    .map(|(u, v)| (u, v, 1.0));
    let sparse = SparseDistanceMatrix::from_triplets(8, &edges).unwrap();
    let params = RipsParams::new(2).with_modulus(2).with_threads(2);
    let combined = rips_cycles_with_classes_sparse(&sparse, &params).unwrap();
    let (explained, cycles) = &combined;
    assert_eq!(explained.spaces.len(), 1);
    assert_eq!(explained.class_count(), 2);
    assert_eq!(cycles.len(), 2);
    let evaluate = |basis: usize, cycle: usize| {
        explained.spaces[0].basis[basis]
            .cocycle
            .terms
            .iter()
            .filter_map(|term| {
                cycles[cycle]
                    .terms
                    .iter()
                    .find(|edge| (edge.u, edge.v) == (term.u, term.v))
                    .map(|edge| term.coefficient * edge.coefficient)
            })
            .sum::<u32>()
            % 2
    };
    assert_eq!(
        [
            [evaluate(0, 0), evaluate(0, 1)],
            [evaluate(1, 0), evaluate(1, 1)]
        ],
        [[0, 1], [1, 0]]
    );
    check_combined_witnesses(
        combined,
        rips_cycles_sparse(&sparse, &params).unwrap(),
        rips_persistence_with_classes_sparse(&sparse, &params).unwrap(),
    );
}

fn check_combined_witnesses(
    (explained, cycles): (ExplainedDiagram, Vec<HomologyCycle>),
    cycles_only: CycleDiagram,
    classes_only: ExplainedDiagram,
) {
    assert_eq!(explained.diagram.bars, cycles_only.diagram.bars);
    assert_eq!(explained.diagram.bars, classes_only.diagram.bars);
    assert_eq!(cycles, cycles_only.cycles);
    assert_eq!(explained.spaces, classes_only.spaces);
}

#[test]
fn cycle_graph_metrics_tie_everywhere() {
    for n in 4..=9 {
        let dist = cycle_metric(n);
        for modulus in [2, 3, 5, 32749] {
            for threshold in [None, Some(1.0), Some(2.0), Some(3.0)] {
                check_dense(&dist, modulus, threshold);
            }
        }
    }
}

#[test]
fn rounded_clouds_force_ties() {
    for seed in 1..=6u64 {
        let mut rng = Rng(0x9e37_79b9_7f4a_7c15 ^ seed);
        let n = 8 + (seed as usize) % 4;
        let dist = integer_cloud(&mut rng, n, 6.0);
        for modulus in [2, 3, 5, 32749] {
            for threshold in [None, Some(3.0)] {
                check_dense(&dist, modulus, threshold);
            }
        }
    }
}

#[test]
fn sparse_input_matches_the_diagram() {
    for seed in 1..=6u64 {
        let mut rng = Rng(0xd1b5_4a32_d192_ed03 ^ seed);
        let n = 10;
        let mut weight = HashMap::new();
        for v in 1..n {
            for u in 0..v {
                if rng.next() % 2 == 0 {
                    weight.insert((u, v), 1.0 + (rng.next() % 3) as f64);
                }
            }
        }
        let triplets: Vec<_> = weight.iter().map(|(&(u, v), &w)| (u, v, w)).collect();
        let sparse = SparseDistanceMatrix::from_triplets(n, &triplets).unwrap();
        let dense = matrix_from(n, |j, i| {
            weight.get(&(j, i)).copied().unwrap_or(f64::INFINITY)
        });
        for modulus in [2, 3, 5] {
            let params = params(modulus, None);
            let got = rips_cycles_sparse(&sparse, &params).unwrap();
            let want = rips_persistence_sparse(&sparse, &params).unwrap();
            assert_eq!(got.diagram.bars, want.bars);
            check_diagram(&dense, &got, modulus as u64, f64::INFINITY);
        }
    }
}

#[test]
fn unsupported_parameters_are_errors() {
    let dist = unit_square();
    let no_h1 = RipsParams::new(0);
    assert!(rips_cycles(&dist, &no_h1).is_err());
    assert!(rips_cycles_with_classes(&dist, &no_h1).is_err());
    let collapse = RipsParams::new(1).with_edge_collapse();
    assert!(rips_cycles(&dist, &collapse).is_err());
    assert!(rips_cycles_with_classes(&dist, &collapse).is_err());
}

#[test]
fn a_single_point_has_no_cycles() {
    let dist = DistanceMatrix::from_condensed(vec![]).unwrap();
    let got = rips_cycles(&dist, &RipsParams::new(1)).unwrap();
    assert!(got.cycles.is_empty());
}

#[test]
fn a_wrong_paired_edge_is_an_error() {
    let dist = matrix_from(3, |_, _| 1.0);
    let graph = super::Graph::new(&dist).unwrap();
    let mut pairs = super::H1Pairs {
        tree_edges: vec![graph.edge(1, 2).index, graph.edge(0, 2).index],
        columns: vec![graph.edge(0, 2)],
        pivots: [(0, (1, 0))].into_iter().collect(),
    };
    assert!(super::h1_cycles(&dist, 2, &pairs).is_err());
    pairs.columns[0] = graph.edge(0, 1);
    assert!(super::h1_cycles(&dist, 2, &pairs).is_ok());
    pairs.columns[0].diameter = 0.0;
    assert!(super::h1_cycles(&dist, 2, &pairs).is_err());
    pairs.columns[0].diameter = 1.0;
    pairs.tree_edges[1] = graph.edge(0, 1).index;
    assert!(super::h1_cycles(&dist, 2, &pairs).is_err());
}

#[test]
fn tied_triangles_reject_future_and_duplicate_pivots() {
    let dist = matrix_from(4, |u, v| match (u, v) {
        (2, 3) => f64::INFINITY,
        _ => 1.0,
    });
    let graph = super::Graph::new(&dist).unwrap();
    let first = graph.bt.rank(&[0, 1, 3]);
    let second = graph.bt.rank(&[0, 1, 2]);
    // The projected boundaries are +01 and +01 -02, in that order.
    let mut pairs = super::H1Pairs {
        tree_edges: vec![
            graph.edge(1, 3).index,
            graph.edge(0, 3).index,
            graph.edge(1, 2).index,
        ],
        columns: vec![graph.edge(0, 1), graph.edge(0, 2)],
        pivots: [(first, (1, 0)), (second, (2, 1))].into_iter().collect(),
    };
    assert!(super::h1_cycles(&dist, 3, &pairs).unwrap().is_empty());
    assert_eq!(STORED_ENTRIES.with(Cell::get), 2);
    let wrong = super::disagreement("the latest edge is not the paired edge");
    for (a, b) in [(1, 0), (0, 0), (1, 1)] {
        pairs.pivots.insert(first, (1, a));
        pairs.pivots.insert(second, (2, b));
        assert_eq!(super::h1_cycles(&dist, 3, &pairs).unwrap_err(), wrong);
    }
}

#[test]
fn tied_clique_needs_no_stored_columns() {
    let dist = matrix_from(24, |_, _| 0.0);
    for p in [2, 3, 5, 32749] {
        let got = rips_cycles(&dist, &params(p, None)).unwrap();
        assert!(got.cycles.is_empty());
        assert_eq!(STORED_ENTRIES.with(Cell::get), 0);
    }
}

#[test]
fn essential_paths_reject_disconnected_and_late_tree_edges() {
    let dist = matrix_from(4, |_, _| 1.0);
    let graph = super::Graph::new(&dist).unwrap();
    let mut pairs = super::H1Pairs {
        tree_edges: vec![graph.edge(0, 2).index, graph.edge(1, 3).index],
        columns: vec![graph.edge(2, 3)],
        ..Default::default()
    };
    assert_eq!(
        super::h1_cycles(&dist, 3, &pairs).unwrap_err(),
        super::disagreement("a cycle edge joins two components")
    );
    pairs.tree_edges.push(graph.edge(0, 1).index);
    assert_eq!(
        super::h1_cycles(&dist, 3, &pairs).unwrap_err(),
        super::disagreement("a forest edge follows the cycle edge")
    );
}

fn edge_terms(cycle: &HomologyCycle) -> Vec<(usize, usize, u32)> {
    cycle
        .terms
        .iter()
        .map(|t| (t.u, t.v, t.coefficient))
        .collect()
}

#[test]
fn two_deaths_reuse_one_signed_boundary() {
    let dist = matrix_from(5, |u, v| match (u, v) {
        (0, 4) => 2.0,
        (0, 3) => 1.5,
        (0, _) | (_, 4) => 1.0,
        _ => f64::INFINITY,
    });
    for p in [2, 3, 5, 32749] {
        let got = rips_cycles(&dist, &params(p, Some(2.0))).unwrap();
        assert_eq!(got.cycles.len(), 2);
        assert_eq!(
            edge_terms(&got.cycles[0]),
            [(0, 1, 1), (0, 2, p - 1), (1, 4, 1), (2, 4, p - 1)]
        );
        assert_eq!(
            edge_terms(&got.cycles[1]),
            [(0, 2, p - 1), (0, 3, 1), (2, 4, p - 1), (3, 4, 1)]
        );
        // Both reductions use +03 -04. They leave -03 and +01.
        assert_eq!(STORED_ENTRIES.with(Cell::get), 4);
    }
}

#[test]
fn fan_reduces_through_every_diagonal_to_the_signed_perimeter() {
    let n = 65;
    let dist = matrix_from(n, |u, v| {
        if u + 1 == v || (u, v) == (0, n - 1) {
            1.0
        } else if u == 0 {
            2.0
        } else {
            f64::INFINITY
        }
    });
    let sparse = dist.to_sparse_at(2.0).unwrap();
    for p in [2, 3, 5, 32749] {
        let mut perimeter = vec![(0, 1, 1), (0, n - 1, p - 1)];
        perimeter.extend((1..n - 1).map(|i| (i, i + 1, 1)));
        for (limit, death) in [(1.0, f64::INFINITY), (2.0, 2.0)] {
            let settings = params(p, Some(limit));
            let got = rips_cycles_sparse(&sparse, &settings).unwrap();
            assert_eq!(got.cycles, rips_cycles(&dist, &settings).unwrap().cycles);
            assert_eq!(got.cycles.len(), 1);
            let cycle = &got.cycles[0];
            assert_eq!(
                (cycle.birth, cycle.death, cycle.birth_edge),
                (1.0, death, (0, 1))
            );
            assert_eq!(edge_terms(cycle), perimeter);
        }
        // The first and last columns keep one edge each. Each interior
        // column keeps the two diagonals of its triangle.
        assert_eq!(STORED_ENTRIES.with(Cell::get), 2 * (n - 3));
    }
}

#[test]
fn overlapping_paths_cancel_after_normalizing_a_negative_pivot() {
    let dist = matrix_from(6, |u, v| match (u, v) {
        (1, 4) => 2.0,
        (0, 5) => 3.0,
        (0, 4) => 4.0,
        _ if u + 1 == v => 1.0,
        _ => f64::INFINITY,
    });
    for p in [2, 3, 5, 32749] {
        let got = rips_cycles(&dist, &params(p, Some(4.0))).unwrap();
        check_diagram(&dist, &got, u64::from(p), 4.0);
        assert_eq!(got.cycles.len(), 2);
        let essential = &got.cycles[0];
        assert_eq!(essential.birth_edge, (1, 4));
        assert_eq!(essential.death, f64::INFINITY);
        let finite = &got.cycles[1];
        assert_eq!(finite.birth_edge, (0, 5));
        assert_eq!(finite.death, 4.0);
        assert_eq!(
            edge_terms(finite),
            [(0, 1, p - 1), (0, 5, 1), (1, 4, p - 1), (4, 5, p - 1)]
        );
    }
}

#[test]
fn store_size_is_reported() {
    let mut rng = Rng(0x2545_f491_4f6c_dd1d);
    let dist = integer_cloud(&mut rng, 24, 5.0);
    let got = rips_cycles(&dist, &params(2, None)).unwrap();
    let stored = STORED_ENTRIES.with(Cell::get);
    eprintln!(
        "cycles: {} H1 bars, {stored} stored entries",
        got.cycles.len()
    );
    assert!(stored > 0);
}

fn small_matrix() -> impl Strategy<Value = (usize, Vec<u8>)> {
    (3usize..=9).prop_flat_map(|n| {
        proptest::collection::vec(1u8..=4, n * (n - 1) / 2).prop_map(move |values| (n, values))
    })
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(48))]

    #[test]
    fn random_integer_matrices(
        (n, values) in small_matrix(),
        modulus in prop::sample::select(vec![2u32, 3, 5]),
        threshold in proptest::option::of(1u8..=4),
    ) {
        let mut values = values.into_iter();
        let dist = matrix_from(n, |_, _| values.next().unwrap() as f64);
        check_dense(&dist, modulus, threshold.map(f64::from));
    }
}

#[test]
fn direct_claims_preserve_signed_pairs_and_class_columns() {
    let mut rng = Rng(2327);
    let graphs = [
        unit_square(),
        cycle_metric(9),
        matrix_from(6, |_, _| 0.0),
        integer_cloud(&mut rng, 18, 8.0),
    ];
    for matrix in graphs {
        for field in [2, 3, 47] {
            for threshold in [1.0, f64::INFINITY] {
                let graph = matrix.to_sparse_at(threshold).unwrap();
                let solve = |direct, keep_pairs| {
                    let mut settings = params(field, Some(threshold));
                    let mut raw = Vec::new();
                    let capture = super::H1Capture {
                        classes: Some(&mut raw),
                        keep_pairs,
                    };
                    let (diagram, pairs) = if direct {
                        crate::solver::capture_h1(&graph, &settings, capture)
                    } else {
                        settings.use_emergent_pairs = false;
                        settings.use_apparent_pairs = false;
                        crate::solver::solve(&graph, &settings, capture)
                    }
                    .unwrap();
                    (diagram.bars, pairs, raw)
                };
                let full = solve(false, true);
                assert_eq!(solve(true, true), full);
                let (bars, _, classes) = solve(true, false);
                assert_eq!(bars, full.0);
                assert_eq!(classes, full.2);
            }
        }
    }
}
