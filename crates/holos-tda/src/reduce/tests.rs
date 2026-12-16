use std::collections::BinaryHeap;

use rustc_hash::FxHashMap;

use super::coboundary::Band;
use super::dim0::EdgeKey;
use super::*;
use crate::distances::Distances;
use crate::field::{Coeffs, Entry, Fp, HeapEntry, Z2, counters};
use crate::simplex::Simplex;
use crate::union_find::UnionFind;
use crate::{Diagram, DistanceMatrix, RipsParams, SparseDistanceMatrix};

#[path = "tests/birth.rs"]
mod birth;
#[path = "tests/counters.rs"]
mod heap_counters;
#[path = "tests/ties.rs"]
mod ties;

#[test]
fn sparse_cliques_reject_an_overflowing_intermediate_dimension() {
    // Two 16-vertex cliques share a facet. Truncating a pivot index
    // used to leave a spurious essential H15 class.
    let mut edges = Vec::new();
    for u in 50..65 {
        for v in u + 1..67 {
            edges.push((u, v, 1.0));
        }
    }
    let graph = SparseDistanceMatrix::from_triplets(67, &edges).unwrap();
    let params = RipsParams {
        modulus: 32749,
        ..RipsParams::new(59)
    };
    assert_eq!(
        crate::rips_persistence_sparse(&graph, &params).unwrap_err(),
        crate::Error::IndexOverflow {
            n: 67,
            dim: 59,
            modulus: 32749,
            max_vertices: 52,
        }
    );
}

struct Rng(u64);
impl Rng {
    fn new(seed: u64) -> Self {
        Rng(seed | 1)
    }
    fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }
    fn unit(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 / (1u64 << 53) as f64
    }
}

fn cloud(rng: &mut Rng, n: usize, coord_dim: usize) -> DistanceMatrix {
    let points: Vec<Vec<f64>> = (0..n)
        .map(|_| (0..coord_dim).map(|_| rng.unit()).collect())
        .collect();
    DistanceMatrix::from_points(&points).unwrap()
}

/// A lattice, where distances repeat and the heap sees many ties.
fn lattice(side: usize) -> DistanceMatrix {
    let mut points = Vec::new();
    for i in 0..side {
        for j in 0..side {
            points.push(vec![i as f64, j as f64]);
        }
    }
    DistanceMatrix::from_points(&points).unwrap()
}

/// One heap entry as the bits that must not move.
type Bits = (u64, u64);

fn bits(e: Entry) -> Bits {
    (e.diameter.to_bits(), e.payload)
}

fn term_bits(entries: &[Entry]) -> Vec<Bits> {
    entries.iter().copied().map(bits).collect()
}

fn compare_band(dist: &(impl Distances + Sync), params: &RipsParams, ops: impl Coeffs + Sync) {
    let params = RipsParams {
        modulus: ops.modulus(),
        ..params.clone()
    };
    let mut engine = Engine::new(dist, &params, ops).unwrap();
    let (columns, _) = engine.dim0_pairs(&mut Diagram::default(), None, false);
    let full = Band {
        dim: 1,
        through: engine.effective_threshold,
    };
    let mut work = ColumnScratch::default();
    let mut reference = ColumnScratch::default();
    let mut owners: FxHashMap<u64, (u64, Simplex, Vec<Entry>)> = FxHashMap::default();
    for column in columns {
        let claimed = |i| owners.contains_key(&i);
        let get = |i| owners.get(&i).map(|(c, s, v)| (*c, *s, v.as_slice()));
        let expected = engine.reduce_through(column, full, &mut reference, claimed, get);
        let actual = engine.reduce_column(column, 1, &mut work, claimed, get);
        assert_eq!(actual.map(bits), expected.map(bits));
        let v = engine.column_terms(&mut reference);
        let expected_terms = term_bits(v);
        assert_eq!(expected_terms, term_bits(engine.column_terms(&mut work)));
        // Force the sweep even on short and zero bars. On the larger
        // cloud sample zero bars to bound the cost of a full rescan.
        let sample = dist.len() < 64
            || column.index % 16 == 0
            || expected.is_none_or(|p| p.diameter > column.diameter);
        if let Some(edges) = engine.edge_order.as_ref().filter(|_| sample) {
            let swept = engine.sweep_tail(edges, column, -1.0, &mut work, get);
            assert_eq!(swept.map(bits), expected.map(bits));
            assert_eq!(expected_terms, term_bits(engine.column_terms(&mut work)));
        }
        if let Some(p) = expected {
            owners.insert(
                engine.ops.index(p),
                (engine.ops.coeff(p), column, v.to_vec()),
            );
        }
    }
}

#[test]
fn a_bounded_pass_preserves_signed_pivots_and_reduction_vectors() {
    let mut rng = Rng::new(0x3a250f61);
    for dist in [
        wheel(false),
        DistanceMatrix::from_condensed(vec![
            0.5,
            f64::INFINITY,
            1.0,
            2.5,
            2.0,
            2.0,
            0.5,
            f64::INFINITY,
            0.5,
            f64::INFINITY,
        ])
        .unwrap(),
        tie_graph(&mut rng, 24, 3, false),
        tie_graph(&mut rng, 19, 3, true),
        cloud(&mut rng, 36, 3),
        cloud(&mut rng, 71, 2),
    ] {
        for mask in 0..4 {
            let params = RipsParams {
                threshold: Some(f64::INFINITY),
                use_apparent_pairs: mask & 1 != 0,
                use_emergent_pairs: mask & 2 != 0,
                ..RipsParams::new(1)
            };
            compare_band(&dist, &params, Z2);
            compare_band(&dist, &params, Fp::new(47));
            compare_band(&dist, &params, Fp::new(32749));
            compare_band(
                &dist.to_sparse_at(f64::INFINITY).unwrap(),
                &params,
                Fp::new(3),
            );
        }
    }
}

// The rim closes at 1. Each new spoke except the first and last
// extends the cocycle. The last spoke fills the disk at 2.5.
fn wheel(tied_chords: bool) -> DistanceMatrix {
    wheel_with_spokes(tied_chords, |i| 1.0 + (i + 1) as f64 / 64.0)
}

fn wheel_with_spokes(tied_chords: bool, spoke: impl Fn(usize) -> f64) -> DistanceMatrix {
    let center = 40;
    let mut edges = vec![f64::INFINITY; center * (center + 1) / 2];
    let mut set = |u: usize, v: usize, d| edges[v * (v - 1) / 2 + u] = d;
    set(0, 1, 1.0);
    set(0, center - 1, 0.01);
    for i in 1..center - 1 {
        set(i, i + 1, i as f64 / 64.0);
    }
    for i in 0..center - 1 {
        set(i, center, spoke(i));
    }
    set(center - 1, center, 2.5);
    // The chords cover the bit matrices even at the largest prime.
    let mut next = 3.0;
    for v in 2..center - 1 {
        for u in 0..v - 1 {
            set(u, v, if tied_chords { 2.5 } else { next });
            next += 1.0;
        }
    }
    DistanceMatrix::from_condensed(edges).unwrap()
}

#[test]
fn the_sweep_resumes_after_folds_and_matches_the_parallel_registry() {
    for wheel in [wheel(false), wheel(true)] {
        check_wheel(&wheel, Z2, 38);
        for p in [3, 5, 47, 32749] {
            check_wheel(&wheel, Fp::new(p), 38);
        }
    }
}

#[test]
fn a_short_prefix_grows_before_the_tied_death() {
    let wheel = wheel_with_spokes(true, |i| {
        let start = if i < 3 { 1.5 } else { 2.0 };
        start + i as f64 / 128.0
    });
    check_wheel(&wheel, Z2, 2);
    check_wheel(&wheel, Fp::new(47), 2);
}

fn check_wheel(wheel: &DistanceMatrix, ops: impl Coeffs + Sync, early_terms: usize) {
    let params = RipsParams {
        modulus: ops.modulus(),
        threads: 2,
        threshold: Some(f64::INFINITY),
        ..RipsParams::new(1)
    };
    let mut engine = Engine::new(wheel, &params, ops).unwrap();
    let mut diagram = Diagram::default();
    let (columns, _) = engine.dim0_pairs(&mut diagram, None, false);
    let edge = *columns.iter().find(|edge| edge.diameter == 1.0).unwrap();
    let prefix = Band {
        dim: 1,
        through: 2.0,
    };
    let mut work = ColumnScratch::default();
    let unowned = |_| None::<(u64, Simplex, &[Entry])>;
    let full = Band {
        dim: 1,
        through: engine.effective_threshold,
    };
    let expected = engine
        .reduce_through(edge, full, &mut work, |_| false, unowned)
        .unwrap();
    let expected_terms = term_bits(engine.column_terms(&mut work));
    assert!(
        engine
            .reduce_through(edge, prefix, &mut work, |_| false, unowned)
            .is_none()
    );
    assert_eq!(work.reduction.len(), early_terms);
    let edges = engine.edge_order.as_ref().unwrap();
    let pivot = engine
        .sweep_tail(edges, edge, prefix.through, &mut work, unowned)
        .unwrap();
    assert_eq!(pivot.diameter, 2.5);
    assert_eq!(bits(pivot), bits(expected));
    assert_eq!(term_bits(engine.column_terms(&mut work)), expected_terms);
    let actual = engine
        .reduce_column(edge, 1, &mut work, |_| false, unowned)
        .unwrap();
    assert_eq!(bits(actual), bits(expected));
    assert_eq!(term_bits(engine.column_terms(&mut work)), expected_terms);
    check_wheel_registry(engine, &columns);
}

#[test]
fn the_parallel_tied_sweep_folds_registered_spokes() {
    check_registered_spokes(wheel(true), 38);
    // A single tie after the prefix contains 36 more spokes.
    let late = wheel_with_spokes(true, |i| if i < 3 { 1.5 + i as f64 / 8.0 } else { 2.25 });
    check_registered_spokes(late, 2);
}

fn check_registered_spokes(wheel: DistanceMatrix, early: usize) {
    let params = RipsParams {
        modulus: 5,
        threads: 2,
        threshold: Some(2.5),
        use_apparent_pairs: false,
        ..RipsParams::new(1)
    };
    let mut engine = Engine::new(&wheel, &params, Fp::new(5)).unwrap();
    let (columns, _) = engine.dim0_pairs(&mut Diagram::default(), None, false);
    let (rim, earlier) = columns.split_last().unwrap();
    assert_eq!(rim.diameter, 1.0);
    assert_eq!(earlier.iter().filter(|e| e.diameter <= 2.0).count(), early);
    check_wheel_registry(engine, &columns);
}

fn check_wheel_registry(
    mut engine: Engine<'_, impl Coeffs + Sync, DistanceMatrix>,
    columns: &[Simplex],
) {
    assert!(engine.edge_order.is_some());
    let parallel = engine.parallel_pivot_registry(columns, 1, 2);
    assert!(
        parallel
            .iter()
            .any(|&(_, _, col, d)| col + 1 == columns.len() && d == 2.5f64.to_bits())
    );
    engine.edge_order = None;
    assert_eq!(parallel, engine.parallel_pivot_registry(columns, 1, 2));
    let heap = engine.reduce_dimension(columns, 1, &Pivots::default(), &mut Diagram::default());
    assert_eq!(parallel.len(), heap.len());
    for (index, coefficient, col, _) in parallel {
        assert_eq!(heap[&index], (coefficient, col));
    }
}

#[test]
fn reducer_fold_skips_rows_through_the_pivot() {
    fn check(ops: impl Coeffs + Sync, diameter: f64) {
        let dist = DistanceMatrix::from_condensed(vec![diameter, 1.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let params = RipsParams {
            threshold: Some(diameter),
            ..RipsParams::new(1)
        };
        let engine = Engine::new(&dist, &params, ops).unwrap();
        let ops = &engine.ops;
        // In the sum of the coboundaries of edges (1, 3) and (1, 2),
        // triangle (1, 2, 3) cancels. The remaining triangles are (0, 1, 3)
        // and (0, 1, 2), in that order.
        let lead = Simplex {
            diameter: 1.0,
            index: 4,
        };
        let pivot = ops.pack(diameter, 1, 1);
        let mut work = ColumnScratch::default();
        let band = Band {
            dim: 1,
            through: diameter,
        };
        engine.fold_reducer(pivot, 1, lead, &[ops.pack(1.0, 2, 1)], band, &mut work);
        let factor = ops.neg(1);
        assert_eq!(
            work.coboundary.into_vec(),
            [HeapEntry::new(ops.pack(diameter, 0, factor))]
        );
        assert_eq!(
            work.reduction.pop(),
            Some(HeapEntry::new(ops.pack(1.0, 4, factor)))
        );
        assert_eq!(
            work.reduction.pop(),
            Some(HeapEntry::new(ops.pack(1.0, 2, factor)))
        );
    }

    for diameter in [1.0, 2.0] {
        check(Z2, diameter);
        check(Fp::new(3), diameter);
    }
}

/// What one construction of a working column did.
#[derive(Default)]
struct Built {
    pivot: Option<Bits>,
    popped: Vec<Bits>,
    entries: usize,
    capacity: usize,
    comparisons: u64,
}

/// Totals over a whole run, for the mechanism report.
#[derive(Default)]
struct Totals {
    entries: usize,
    capacity: usize,
    comparisons: u64,
}

impl Totals {
    fn add(&mut self, b: &Built) {
        self.entries += b.entries;
        self.capacity = self.capacity.max(b.capacity);
        self.comparisons += b.comparisons;
    }
}

/// Drain `heap` with the field's cancellation and record what it gave.
fn drain<C: Coeffs, D: Distances>(
    engine: &Engine<'_, C, D>,
    heap: &mut BinaryHeap<HeapEntry>,
    pivot: Option<Entry>,
    built: &mut Built,
) {
    built.pivot = pivot.map(bits);
    built.entries = heap.len();
    built.capacity = heap.capacity();
    while let Some(e) = engine.ops.pop_pivot(heap) {
        built.popped.push(bits(e));
    }
}

/// A graph with a small distance palette, so many triangles tie their
/// edges; `keep` of four pairs get an edge, the rest are absent.
fn tie_graph(rng: &mut Rng, n: usize, keep: u64, zero: bool) -> DistanceMatrix {
    let palette: &[f64] = if zero {
        &[0.0, 0.0, 1.0, 1.0]
    } else {
        &[0.5, 1.0, 1.0, 1.5, 2.0, 2.0, 3.0]
    };
    let mut condensed = Vec::new();
    for _ in 0..n * (n - 1) / 2 {
        condensed.push(if rng.next_u64() % 4 < keep {
            palette[(rng.next_u64() % palette.len() as u64) as usize]
        } else {
            f64::INFINITY
        });
    }
    DistanceMatrix::from_condensed(condensed).unwrap()
}

/// The row test against the neighbor-list classifier, edge by edge: on
/// every cycle edge of a graph, with the rows activated exactly (as the
/// filtration sweep does) and over-activated through the whole graph,
/// the two must agree. Covers `w` above, between,
/// and below the edge's ends, zero distances, all-equal graphs,
/// absent edges, and disconnected graphs.
#[test]
fn rows_agree_with_the_classifier_on_every_cycle_edge() {
    let mut rng = Rng::new(0x51ed_270e_c9c0_ffee);
    let mut tested = 0usize;
    let mut params = RipsParams {
        threshold: Some(2.5),
        ..RipsParams::default()
    };
    for case in 0..40 {
        let n = 8 + case % 23;
        let dist = tie_graph(&mut rng, n, 1 + case as u64 % 3, case % 5 == 0);
        let threshold = if case % 7 == 0 { f64::MAX } else { 2.5 };
        params.threshold = Some(threshold);
        let engine = Engine::new(&dist, &params, Z2).unwrap();
        let mut sorted = engine.edges();
        sorted.sort_unstable_by(|a, b| {
            a.diameter
                .total_cmp(&b.diameter)
                .then(b.index.cmp(&a.index))
        });
        let mut full = crate::adjacency::Rows::new(n);
        let mut verts = Vec::new();
        for e in &sorted {
            engine.bt.unrank(e.index, 1, n, &mut verts);
            full.set(verts[0], verts[1]);
        }
        let mut exact = crate::adjacency::Rows::new(n);
        let mut uf = UnionFind::new(n);
        let mut pairs = PairScratch::default();
        let mut group = 0;
        while group < sorted.len() {
            let d = sorted[group].diameter;
            let mut end = group;
            while end < sorted.len() && sorted[end].diameter == d {
                engine.bt.unrank(sorted[end].index, 1, n, &mut verts);
                exact.set(verts[0], verts[1]);
                end += 1;
            }
            for e in &sorted[group..end] {
                engine.bt.unrank(e.index, 1, n, &mut verts);
                let (ru, rv) = (uf.find(verts[0]), uf.find(verts[1]));
                if ru != rv {
                    uf.link(ru, rv);
                    continue;
                }
                let classifier = engine
                    .zero_apparent(&verts, *e, 1, Pairing::Cofacet, &mut pairs)
                    .is_some();
                let by_exact = exact.pairs_edge(&dist, verts[0], verts[1], d);
                let by_full = full.pairs_edge(&dist, verts[0], verts[1], d);
                assert_eq!(
                    by_exact, classifier,
                    "case {case} edge {:?} exact rows",
                    verts
                );
                assert_eq!(
                    by_full, classifier,
                    "case {case} edge {:?} full rows",
                    verts
                );
                tested += 1;
            }
            group = end;
        }
    }
    assert!(tested > 2000, "{tested} cycle edges tested");
}

/// Build every column's working coboundary both ways and require the
/// same pivot and the same drained sequence. Returns the reference and
/// the shipped totals.
fn heaps_agree<C: Coeffs + Sync>(
    label: &str,
    dist: &DistanceMatrix,
    params: &RipsParams,
    ops: C,
) -> (Totals, Totals) {
    let mut engine = Engine::new(dist, params, ops).unwrap();
    let mut diagram = Diagram::default();
    let edges = engine.edges();
    let (mut columns, _) = engine.dim0_pairs(&mut diagram, None, false);
    let mut simplices = edges;
    let mut prev_pivots: Pivots = FxHashMap::default();
    let mut reference = Totals::default();
    let mut shipped = Totals::default();

    let mut heap_a: BinaryHeap<HeapEntry> = BinaryHeap::new();
    let mut work = ColumnScratch::default();
    let mut buf_a: Vec<Entry> = Vec::new();
    let mut verts = Vec::new();
    let mut cofacet_verts = Vec::new();
    let mut pairs = PairScratch::default();

    for dim in 1..=engine.max_dim {
        let band = Band {
            dim,
            through: engine.effective_threshold,
        };
        for &column in &columns {
            // The pivot map decides whether the emergent shortcut can
            // fire, so both answers are exercised. Under `true` no
            // shortcut fires and every column builds its heap.
            for claimed in [false, true] {
                let mut a = Built::default();
                let mut b = Built::default();
                heap_a.clear();
                counters::reset();
                let pivot = engine.init_coboundary_reference(
                    column,
                    dim,
                    |_| claimed,
                    &mut heap_a,
                    &mut buf_a,
                    &mut verts,
                    &mut cofacet_verts,
                    &mut pairs,
                );
                a.comparisons = counters::comparisons();
                drain(&engine, &mut heap_a, pivot, &mut a);

                work.coboundary.clear();
                counters::reset();
                let pivot = engine.init_coboundary(column, band, |_| claimed, &mut work);
                let pivot = pivot.or_else(|| work.coboundary.peek().map(|entry| entry.entry()));
                b.comparisons = counters::comparisons();
                drain(&engine, &mut work.coboundary, pivot, &mut b);

                assert_eq!(a.pivot, b.pivot, "{label}: init pivot, dim {dim}");
                assert_eq!(a.popped, b.popped, "{label}: init pops, dim {dim}");
                assert_eq!(a.entries, b.entries, "{label}: init entries, dim {dim}");
                reference.add(&a);
                shipped.add(&b);

                let mut a = Built::default();
                let mut b = Built::default();
                heap_a.clear();
                counters::reset();
                engine.build_full_coboundary_reference(column, dim, &mut heap_a, &mut verts);
                a.comparisons = counters::comparisons();
                drain(&engine, &mut heap_a, None, &mut a);
                work.coboundary.clear();
                counters::reset();
                let emergent = engine.init_coboundary(column, band, |_| true, &mut work);
                assert!(emergent.is_none());
                b.comparisons = counters::comparisons();
                drain(&engine, &mut work.coboundary, None, &mut b);
                assert_eq!(a.popped, b.popped, "{label}: full pops, dim {dim}");
                reference.add(&a);
                shipped.add(&b);
            }
        }
        let pivots = engine.reduce_dimension(&columns, dim, &prev_pivots, &mut diagram);
        if dim < engine.max_dim {
            (simplices, columns) =
                engine.assemble(&simplices, dim + 1, &pivots, dim + 1 < engine.max_dim);
        }
        prev_pivots = pivots;
    }
    (reference, shipped)
}

// The bulk heapify must give the pivot and the whole cancelled pop
// sequence the sift-up loop gives, over Z/2 and over odd primes, with
// the emergent shortcut on and off.
#[test]
fn the_bulk_heapify_pops_the_same_entries() {
    let mut rng = Rng::new(0x8eaa_1f70_0000_0001);
    let inputs = [
        ("cube", cloud(&mut rng, 40, 3)),
        ("plane", cloud(&mut rng, 30, 2)),
        ("lattice", lattice(5)),
    ];
    let mut entries = 0usize;
    for (label, dist) in &inputs {
        for max_dim in [1usize, 2] {
            for emergent in [true, false] {
                let mut params = RipsParams::new(max_dim);
                params.use_emergent_pairs = emergent;
                // The engine takes its field directly, so the modulus
                // here picks the arithmetic and not a parameter.
                for modulus in [2u64, 3, 5] {
                    let (a, b) = if modulus == 2 {
                        heaps_agree(label, dist, &params, Z2)
                    } else {
                        heaps_agree(label, dist, &params, Fp::new(modulus))
                    };
                    assert_eq!(a.entries, b.entries, "{label}: heap entries");
                    entries += b.entries;
                }
            }
        }
    }
    assert!(entries > 0, "no working column was built");
}

/// A sparse matrix that keeps the pairs at or below `keep` of a cloud,
/// so the sparse `get` and the sparse enumerator run in the test.
fn sparse_cloud(rng: &mut Rng, n: usize, coord_dim: usize, keep: f64) -> SparseDistanceMatrix {
    let dense = cloud(rng, n, coord_dim);
    let mut triplets = Vec::new();
    for i in 1..n {
        for j in 0..i {
            let d = dense.get(i, j);
            if d <= keep {
                triplets.push((i, j, d));
            }
        }
    }
    SparseDistanceMatrix::from_triplets(n, &triplets).unwrap()
}

/// One apparent-pair answer as the bits that must not move.
fn pair_bits(p: Option<ApparentPair>) -> Option<(u64, u64, usize)> {
    p.map(|p| (p.other.diameter.to_bits(), p.other.index, p.k))
}

/// Query both facet searches on the same simplex and require the same
/// answer, down to the facet's vertices. Returns the number of facet
/// searches that found a facet.
fn facet_searches_agree<C: Coeffs + Sync, D: Distances + Sync>(
    label: &str,
    engine: &Engine<'_, C, D>,
    simplices: &[Simplex],
    dim: usize,
) -> usize {
    let mut verts = Vec::new();
    let mut shipped_verts = Vec::new();
    let mut reference_verts = Vec::new();
    let mut found = 0usize;
    for &s in simplices {
        engine.bt.unrank(s.index, dim, engine.n, &mut verts);
        let shipped = engine.zero_pivot_facet_with(&verts, s, &mut shipped_verts);
        let reference = engine.zero_pivot_facet_reference(&verts, s, dim, &mut reference_verts);
        let key = |r: Option<(Simplex, usize, usize)>| {
            r.map(|(f, k, removed)| (f.diameter.to_bits(), f.index, k, removed))
        };
        assert_eq!(
            key(shipped),
            key(reference),
            "{label}: facet search, dim {dim}"
        );
        if shipped.is_some() {
            assert_eq!(
                shipped_verts, reference_verts,
                "{label}: facet vertices, dim {dim}"
            );
            found += 1;
        }
    }
    found
}

/// Classify every simplex both ways and in both directions, and require
/// the same answer. Returns the number of classifications made.
fn classifiers_agree<C: Coeffs + Sync, D: Distances + Sync>(
    label: &str,
    engine: &Engine<'_, C, D>,
    simplices: &[Simplex],
    dim: usize,
) -> usize {
    let mut verts = Vec::new();
    let mut shipped = PairScratch::default();
    let mut reference = PairScratch::default();
    let mut tested = 0usize;
    for &s in simplices {
        engine.bt.unrank(s.index, dim, engine.n, &mut verts);
        for pairing in [Pairing::Cofacet, Pairing::Facet] {
            if pairing == Pairing::Facet && dim == 0 {
                continue;
            }
            let a = engine.zero_apparent(&verts, s, dim, pairing, &mut shipped);
            let b = engine.zero_apparent_reference(&verts, s, dim, pairing, &mut reference);
            assert_eq!(pair_bits(a), pair_bits(b), "{label}: classifier, dim {dim}");
            if a.is_some() {
                match pairing {
                    Pairing::Facet => assert_eq!(shipped.facet, reference.facet),
                    Pairing::Cofacet => assert_eq!(shipped.cofacet, reference.cofacet),
                }
            }
            tested += 1;
        }
    }
    tested
}

/// Walk the complex of `dist` and check both kernels at every dimension.
fn kernels_agree<D: Distances + Sync>(label: &str, dist: &D, max_dim: usize) -> (usize, usize) {
    let params = RipsParams::new(max_dim);
    let mut engine = Engine::new(dist, &params, Z2).unwrap();
    let mut diagram = Diagram::default();
    let edges = engine.edges();
    let (mut columns, _) = engine.dim0_pairs(&mut diagram, None, false);
    let mut simplices = edges;
    let (mut found, mut tested) = (0usize, 0usize);
    for dim in 1..=engine.max_dim {
        found += facet_searches_agree(label, &engine, &simplices, dim);
        tested += classifiers_agree(label, &engine, &simplices, dim);
        let pivots = engine.reduce_dimension(&columns, dim, &Pivots::default(), &mut diagram);
        if dim < engine.max_dim {
            (simplices, columns) =
                engine.assemble(&simplices, dim + 1, &pivots, dim + 1 < engine.max_dim);
        }
    }
    (found, tested)
}

#[test]
fn every_tetrahedron_tie_pattern_matches_the_facet_reference() {
    // Gaps in the labels exercise the rank change above the omitted vertex.
    let edges = [(1, 3), (1, 5), (3, 5), (1, 8), (3, 8), (5, 8)];
    for low in [0.0, f64::from_bits(1.0f64.to_bits() - 1)] {
        for mask in 0..1usize << edges.len() {
            let triplets = edges
                .iter()
                .enumerate()
                .map(|(i, &(u, v))| (u, v, if mask & (1 << i) == 0 { low } else { 1.0 }))
                .collect::<Vec<_>>();
            let graph = SparseDistanceMatrix::from_triplets(9, &triplets).unwrap();
            let label = format!("low={low}, mask={mask}");
            // Only nonterminal dimensions retain the full simplex list.
            let (found, tested) = kernels_agree(&label, &graph, 4);
            let zero_edges = triplets.iter().filter(|edge| edge.2 == 0.0).count();
            // Each triangle and the tetrahedron have an equal facet.
            // Only zero-length edges have one.
            assert_eq!(found, 4 + 1 + zero_edges, "{label}");
            assert_eq!(tested, 2 * (6 + 4 + 1), "{label}");
        }
    }
}

#[test]
fn the_facet_kernels_agree_with_the_reference() {
    let mut rng = Rng::new(0x8eaa_1f70_0000_0003);
    let (mut found, mut tested) = (0usize, 0usize);
    for (label, dist, max_dim) in [
        ("cube", cloud(&mut rng, 36, 3), 3),
        ("plane", cloud(&mut rng, 30, 2), 2),
        ("lattice", lattice(5), 2),
    ] {
        let (f, t) = kernels_agree(label, &dist, max_dim);
        found += f;
        tested += t;
    }
    for (label, keep, max_dim) in [("sparse-near", 0.35f64, 3), ("sparse-wide", 0.8, 2)] {
        let dist = sparse_cloud(&mut rng, 40, 3, keep);
        let (f, t) = kernels_agree(label, &dist, max_dim);
        found += f;
        tested += t;
    }
    assert!(found > 0, "no facet search found a facet");
    assert!(tested > 0, "no simplex was classified");
}

#[test]
fn the_edge_key_sort_matches_the_comparator() {
    fn check(dist: &(impl Distances + Sync)) {
        let params = RipsParams::new(1);
        let engine = Engine::new(dist, &params, Z2).unwrap();
        let mut want = engine.edges();
        assert!(!want.is_empty(), "no edge to sort");
        want.sort_unstable_by(|a, b| {
            a.diameter
                .total_cmp(&b.diameter)
                .then(b.index.cmp(&a.index))
        });
        let keys = engine.sorted_edge_keys();
        assert_eq!(want.len(), keys.len());
        assert!(
            want.windows(2)
                .all(|pair| pair[0].filtration_key() < pair[1].filtration_key())
        );
        for (edge, key) in want.into_iter().zip(keys) {
            assert_eq!(!(edge.filtration_key() as u64), edge.index);
            let (u, v) = engine.bt.unrank_edge(edge.index, engine.n);
            assert_eq!(key.vertices(), [u, v]);
            assert_eq!(key.diameter().to_bits(), edge.diameter.to_bits());
            assert_eq!(key.index(), edge.index);
        }
    }
    let mut rng = Rng::new(0x8eaa_1f70_0000_0004);
    check(&cloud(&mut rng, 120, 3));
    check(&lattice(9));
    check(&sparse_cloud(&mut rng, 150, 3, 0.4));
    check(&SparseDistanceMatrix::from_triplets(100_001, &[(99_999, 100_000, 1.0)]).unwrap());
    let d = f64::from_bits(1);
    check(&DistanceMatrix::from_condensed(vec![-0.0, d, d]).unwrap());
}

#[test]
fn h0_keeps_combinadic_forest_ranks_across_zero_and_the_next_weight() {
    let d = f64::from_bits(1);
    let dist = DistanceMatrix::from_condensed(vec![-0.0, 0.0, 0.0, f64::INFINITY, d, d]).unwrap();
    let params = RipsParams::new(0).with_threshold(f64::INFINITY);
    let mut engine = Engine::new(&dist, &params, Z2).unwrap();
    let mut forest = Vec::new();
    let mut diagram = Diagram::default();
    let (columns, _) = engine.dim0_pairs(&mut diagram, Some(&mut forest), true);
    assert!(columns.is_empty());
    assert_eq!(forest, [2, 1, 5]);
    assert_eq!(diagram.bars[0].death.to_bits(), d.to_bits());
}

#[test]
fn edge_keys_preserve_both_full_width_endpoints() {
    let v = u32::MAX as usize;
    let key = EdgeKey::new(v - 1, v, f64::MAX);
    assert_eq!(key.vertices(), [v - 1, v]);
    assert_eq!(key.diameter(), f64::MAX);
    let upper = v as u64;
    assert_eq!(key.index(), upper * (upper + 1) / 2 - 1);
    assert!(key < EdgeKey::new(v - 2, v, f64::MAX));
    assert!(EdgeKey::new(0, v, f64::MAX) < EdgeKey::new(v - 2, v - 1, f64::MAX));
}

#[test]
fn tied_cycle_columns_keep_their_order_across_worker_counts() {
    let dist = tie_graph(&mut Rng::new(0x6047), 160, 4, false);
    let columns = |threads, use_adjacency_rows| {
        let params = RipsParams {
            threshold: Some(f64::INFINITY),
            threads,
            use_adjacency_rows,
            ..RipsParams::new(1)
        };
        let mut engine = Engine::new(&dist, &params, Z2).unwrap();
        let mut diagram = Diagram::default();
        let (columns, _) = engine.dim0_pairs(&mut diagram, None, false);
        (columns, diagram.bars)
    };
    let expected = columns(1, false);
    assert!(!expected.0.is_empty());
    for (threads, rows) in [(1, true), (3, true), (3, false)] {
        assert_eq!(columns(threads, rows), expected);
    }
}

#[test]
fn terminal_triangle_columns_match_cofacet_assembly() {
    let mut rng = Rng::new(0xbafef00d);
    for dist in [cloud(&mut rng, 19, 2), cloud(&mut rng, 71, 3)] {
        for mask in 0..4 {
            let params = RipsParams {
                threshold: Some(0.78),
                modulus: 3,
                use_apparent_pairs: mask & 1 != 0,
                use_clearing: mask & 2 != 0,
                ..RipsParams::new(2)
            };
            let mut engine = Engine::new(&dist, &params, Fp::new(3)).unwrap();
            let mut diagram = Diagram::default();
            let edges = engine.edges();
            let (columns, _) = engine.dim0_pairs(&mut diagram, None, false);
            let pivots = engine.reduce_dimension(&columns, 1, &Pivots::default(), &mut diagram);
            assert!(engine.edge_order.is_some());
            let (_, expected) = engine.assemble(&edges, 2, &pivots, false);
            assert_eq!(engine.next_columns(&mut Vec::new(), 2, &pivots), expected);
        }
    }
}

#[test]
fn a_larger_vertex_must_share_a_tetrahedron_to_remove_a_triangle() {
    let mut triplets = vec![(0, 1, 42.0), (62, 63, 10.0), (63, 64, 11.0)];
    for (i, w) in [62, 63, 64, 128].into_iter().enumerate() {
        triplets.push((0, w, i as f64));
        triplets.push((1, w, (i + 4) as f64));
    }
    let dist = SparseDistanceMatrix::from_triplets(129, &triplets).unwrap();
    let params = RipsParams::new(2);
    let engine = Engine::new(&dist, &params, Z2).unwrap();
    let sorted = engine.sorted_edge_keys();
    let mut columns = engine.assemble_h2_from_edges(&sorted, &Pivots::default());
    columns.retain(|c| c.diameter == 42.0);
    assert_eq!(
        columns,
        [Simplex {
            diameter: 42.0,
            index: engine.bt.get(64, 3)
        }]
    );
}
