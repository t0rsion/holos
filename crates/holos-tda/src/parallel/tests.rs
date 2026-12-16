use rustc_hash::FxHashMap;

use crate::field::{Coeffs, Z2};
use crate::reduce::{Engine, Pivots};
use crate::simplex::Simplex;
use crate::{Diagram, DistanceMatrix, RipsParams};

/// Every in-complex edge, in column order: diameter descending, index
/// ascending. The reducer takes any such list, so a test can hand it one
/// without running the dim-0 pass first.
fn edge_columns(
    dist: &DistanceMatrix,
    engine: &Engine<'_, impl Coeffs + Sync, DistanceMatrix>,
) -> Vec<Simplex> {
    let mut columns = Vec::new();
    for i in 1..dist.len() {
        for j in 0..i {
            let diameter = dist.get(i, j);
            if engine.in_complex(diameter) {
                columns.push(Simplex {
                    diameter,
                    index: engine.bt.get(i, 2) + j as u64,
                });
            }
        }
    }
    columns.sort_unstable_by(|a, b| {
        b.diameter
            .total_cmp(&a.diameter)
            .then(a.index.cmp(&b.index))
    });
    columns
}

fn points(seed: u64, n: usize, coord_dim: usize) -> Vec<Vec<f64>> {
    let mut x = seed | 1;
    let mut next = || {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        (x >> 11) as f64 / (1u64 << 53) as f64
    };
    (0..n)
        .map(|_| (0..coord_dim).map(|_| next()).collect())
        .collect()
}

fn grid(side: usize) -> Vec<Vec<f64>> {
    (0..side)
        .flat_map(|a| (0..side).map(move |b| vec![a as f64, b as f64]))
        .collect()
}

/// The pivot registry the workers converge to must not depend on how many
/// of them there are. The check is wider than the diagram: it compares
/// the pivot index, the coefficient, the owning column, and the diameter
/// bits, and it compares the first three against the serial reducer as
/// well.
fn assert_registry_is_worker_invariant(dist: &DistanceMatrix, label: &str) {
    let mut serial_params = RipsParams::new(1);
    serial_params.threads = 1;
    let serial = Engine::new(dist, &serial_params, Z2).unwrap();
    let columns = edge_columns(dist, &serial);
    assert!(columns.len() > 64, "{label}: too few columns to be a gate");
    let empty: Pivots = FxHashMap::default();
    let mut diagram = Diagram::default();
    let want = serial.reduce_dimension(&columns, 1, &empty, &mut diagram);

    let mut first: Option<Vec<(u64, u64, usize, u64)>> = None;
    for budget in [2usize, 3, 4, 8] {
        let mut params = RipsParams::new(1);
        params.threads = budget;
        let engine = Engine::new(dist, &params, Z2).unwrap();
        let got = engine.parallel_pivot_registry(&columns, 1, budget);

        let by_index: Pivots = got
            .iter()
            .map(|&(index, coeff, col, _)| (index, (coeff, col)))
            .collect();
        assert_eq!(
            by_index, want,
            "{label}: {budget} workers disagree with the serial pivot registry"
        );
        match &first {
            None => first = Some(got),
            Some(want) => assert_eq!(
                &got, want,
                "{label}: {budget} workers disagree with 2 workers, diameter bits included"
            ),
        }
    }
}

#[test]
fn pivot_registry_is_worker_invariant_on_a_cloud() {
    let dist = DistanceMatrix::from_points(&points(20260818, 100, 3)).unwrap();
    assert_registry_is_worker_invariant(&dist, "cloud(n=100,d=3)");
}

#[test]
fn pivot_registry_is_worker_invariant_on_ties() {
    // A lattice puts many simplices at one diameter, which is where the
    // workers reorder the most and displace each other the most.
    let dist = DistanceMatrix::from_points(&grid(9)).unwrap();
    assert_registry_is_worker_invariant(&dist, "grid(9x9)");
}

#[test]
fn competing_columns_finish_when_workers_outnumber_edges() {
    use crate::field::Fp;

    // Every edge of this triangle has the same pivot. Only the first
    // column can own it. Suppress another column as a prior death.
    let dist = DistanceMatrix::from_condensed(vec![1.0, 1.0, 1.0]).unwrap();
    let mut params = RipsParams::new(2);
    params.threads = 4;
    params.modulus = 5;
    params.use_apparent_pairs = false;
    params.use_clearing = false;
    let mut engine = Engine::new(&dist, &params, Fp::new(5)).unwrap();
    let columns = edge_columns(&dist, &engine);
    let mut previous = Pivots::default();
    previous.insert(columns[1].index, (1, 0));
    let mut expected = Diagram::default();
    let pivots = engine.reduce_dimension(&columns, 1, &previous, &mut expected);
    assert_eq!(pivots.len(), 1);
    assert_eq!(expected.bars.len(), 1);
    for _ in 0..32 {
        let mut diagram = Diagram::default();
        let got = engine.reduce_dimension_parallel(&columns, 1, &previous, 4, &mut diagram);
        assert_eq!(got, pivots);
        assert_eq!(diagram.bars, expected.bars);
    }
    engine.max_dim = 1;
    let mut diagram = Diagram::default();
    let last = engine.reduce_dimension_parallel(&columns, 1, &previous, 4, &mut diagram);
    assert!(last.is_empty());
    assert_eq!(diagram.bars, expected.bars);
}
#[test]
fn signed_terms_from_two_owner_snapshots_cancel_above_birth() {
    use super::{ColumnScratch, Ctx};
    use crate::SparseDistanceMatrix;
    use crate::field::Fp;
    use std::cell::RefCell;

    for (dim, sign) in [(2, 1), (3, 4)] {
        let [k, a, b, c, x, y] = std::array::from_fn(|i| dim - 1 + i);
        let mut edges = vec![(a, c, 1.0), (b, c, 1.0), (b, x, 2.0), (c, y, 2.0)];
        for u in 0..=k {
            edges.extend((u + 1..=c).map(|v| (u, v, 1.0)));
            edges.extend([(u, x, 2.0), (u, y, 2.0)]);
        }
        let dist = SparseDistanceMatrix::from_triplets(y + 1, &edges).unwrap();
        let params = RipsParams {
            modulus: 5,
            use_apparent_pairs: false,
            ..RipsParams::new(dim)
        };
        let engine = Engine::new(&dist, &params, Fp::new(5)).unwrap();
        let rank = |tail: &[usize]| {
            let mut vertices: Vec<_> = (0..k).collect();
            vertices.extend_from_slice(tail);
            engine.bt.rank(&vertices)
        };
        let columns = [[k, b], [k, c], [b, c]].map(|tail| Simplex {
            index: rank(&tail),
            diameter: 1.0,
        });
        let [r, s, death] = [[k, b, c], [k, a, c], [k, b, x]].map(|tail| rank(&tail));
        let ctx = Ctx {
            columns: &columns,
            dim,
            table: Default::default(),
            empty_v: Default::default(),
        };
        let mut work = ColumnScratch::default();
        assert_eq!(engine.reduce_pass(&ctx, &mut work, 1), None);

        // Column 2 sees column 1 alone at r, then column 1 plus column 0
        // at s. The two copies of column 1 must cancel at y before x.
        let lookups = RefCell::new(Vec::new());
        let owner = |row| {
            lookups.borrow_mut().push(row);
            let snapshot = {
                let entry = ctx.table.get(&row)?;
                assert_eq!((entry.col, entry.coeff), (1, sign));
                assert_eq!(entry.v.len(), usize::from(row == s));
                (entry.coeff, columns[entry.col], entry.v.clone())
            };
            if row == r {
                let mut other = ColumnScratch::default();
                let retry = engine.reduce_pass(&ctx, &mut other, 0).unwrap();
                assert_eq!(retry, 1);
                assert_eq!(engine.reduce_pass(&ctx, &mut other, retry), None);
            }
            Some(snapshot)
        };
        let claimed = |row| ctx.table.contains_key(&row);
        let pivot = engine
            .reduce_column(columns[2], dim, &mut work, claimed, owner)
            .unwrap();
        assert_eq!(lookups.into_inner(), [r, s, death]);
        let signed = |e| (engine.ops.index(e), engine.ops.coeff(e), e.diameter);
        assert_eq!(signed(pivot), (death, sign, 2.0));
        let terms = engine.column_terms(&mut work);
        assert_eq!(terms.len(), 1);
        assert_eq!(signed(terms[0]), (columns[0].index, 4, 1.0));
    }
}
