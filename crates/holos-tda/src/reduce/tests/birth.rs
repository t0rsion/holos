use super::*;

// The edge (1, 5) closes a square at 2. Its join with the path 0-2-3
// and the isolated vertex 4 has an H2 class until (0, 4) enters at 5.
// Joining with two more isolated vertices suspends the class to H3.
fn suspended_path(dim: usize) -> SparseDistanceMatrix {
    let mut edges = vec![(0, 2, 1.0), (2, 3, 1.0), (0, 4, 5.0)];
    for u in [1, 6] {
        for v in [5, 7] {
            edges.push((u, v, if (u, v) == (1, 5) { 2.0 } else { 1.0 }));
        }
    }
    for u in [1, 5, 6, 7] {
        edges.extend([0, 2, 3, 4].map(|v| (u, v, 1.0)));
    }
    let n = if dim == 2 { 8 } else { 10 };
    for u in 8..n {
        edges.extend((0..8).map(|v| (u, v, 1.0)));
    }
    SparseDistanceMatrix::from_triplets(n, &edges).unwrap()
}

fn top_columns(engine: &mut Engine<'_, Fp, impl Distances + Sync>) -> Vec<Simplex> {
    let mut diagram = Diagram::default();
    let (mut columns, _) = engine.dim0_pairs(&mut diagram, None, false);
    let mut seeds = Vec::new();
    let mut pivots = Pivots::default();
    for d in 1..engine.max_dim {
        pivots = engine.reduce_dimension(&columns, d, &pivots, &mut diagram);
        columns = engine.next_columns(&mut seeds, d + 1, &pivots);
    }
    columns
}

fn check_signed_tail(dim: usize, use_apparent_pairs: bool) {
    let dist = suspended_path(dim);
    let params = RipsParams {
        modulus: 5,
        use_apparent_pairs,
        ..RipsParams::new(dim)
    };
    let mut engine = Engine::new(&dist, &params, Fp::new(5)).unwrap();
    let target = engine.bt.rank(&[1, 3, 5, 8][..=dim]);
    let full = Band { dim, through: 5.0 };
    let mut owners: FxHashMap<u64, (u64, Simplex, Vec<Entry>)> = FxHashMap::default();
    let mut work = ColumnScratch::default();
    for column in top_columns(&mut engine) {
        let claimed = |i| owners.contains_key(&i);
        let get = |i| owners.get(&i).map(|(c, s, v)| (*c, *s, v.as_slice()));
        let pivot = engine.reduce_through(column, full, &mut work, claimed, get);
        let terms = engine.column_terms(&mut work);
        if column.index != target {
            if let Some(p) = pivot {
                owners.insert(
                    engine.ops.index(p),
                    (engine.ops.coeff(p), column, terms.to_vec()),
                );
            }
            continue;
        }

        // Only the second term extends across (0, 4). Its sign is negative.
        let death = engine.bt.rank(&[0, 1, 4, 5, 8][..dim + 2]);
        let positive = engine.bt.rank(&[1, 2, 5, 8][..=dim]);
        let negative = engine.bt.rank(&[0, 1, 5, 8][..=dim]);
        let expected = [
            bits(engine.ops.pack(2.0, positive, 1)),
            bits(engine.ops.pack(2.0, negative, 4)),
        ];
        assert_eq!(pivot.map(bits), Some(bits(engine.ops.pack(5.0, death, 4))));
        assert_eq!(term_bits(terms), expected);
        for through in [2.0, 4.0] {
            let prefix = Band { dim, through };
            let early = engine.reduce_through(column, prefix, &mut work, claimed, get);
            assert!(early.is_none());
            assert_eq!(term_bits(engine.column_terms(&mut work)), expected);
        }
        let actual = engine.reduce_column(column, dim, &mut work, claimed, get);
        assert_eq!(actual.map(bits), pivot.map(bits));
        assert_eq!(term_bits(engine.column_terms(&mut work)), expected);
        return;
    }
    panic!("missing H{dim} column at diameter 2");
}

#[test]
fn a_signed_term_gives_the_pivot_above_twice_the_birth_diameter() {
    for dim in [2, 3] {
        for apparent in [false, true] {
            check_signed_tail(dim, apparent);
        }
    }
}

// Each of the d + 1 factors has three components at 1, two at 2, and
// one at 3. Their join has 2^(d + 1) bars in dimension d. One dies at 3.
fn tied_join(dim: usize) -> DistanceMatrix {
    let mut weights = Vec::new();
    for v in 1..4 * (dim + 1) {
        for u in 0..v {
            weights.push(if u / 4 == v / 4 { (v % 4) as f64 } else { 1.0 });
        }
    }
    DistanceMatrix::from_condensed(weights).unwrap()
}

#[test]
fn tied_birth_levels_preserve_pivots_and_signed_terms() {
    for dim in [2, 3] {
        let dist = tied_join(dim);
        let params = RipsParams {
            modulus: 47,
            use_apparent_pairs: false,
            use_emergent_pairs: false,
            ..RipsParams::new(dim)
        };
        let mut engine = Engine::new(&dist, &params, Fp::new(47)).unwrap();
        let full = Band { dim, through: 3.0 };
        let mut owners: FxHashMap<u64, (u64, Simplex, Vec<Entry>)> = FxHashMap::default();
        let mut reference = ColumnScratch::default();
        let mut work = ColumnScratch::default();
        let mut deaths = Vec::new();
        for column in top_columns(&mut engine) {
            let claimed = |i| owners.contains_key(&i);
            let get = |i| owners.get(&i).map(|(c, s, v)| (*c, *s, v.as_slice()));
            let pivot = engine
                .reduce_through(column, full, &mut reference, claimed, get)
                .unwrap();
            let terms = engine.column_terms(&mut reference);
            if column.diameter < full.through {
                let birth = Band {
                    dim,
                    through: column.diameter,
                };
                let early = engine.reduce_through(column, birth, &mut work, claimed, get);
                if pivot.diameter == column.diameter {
                    assert_eq!(early.map(bits), Some(bits(pivot)));
                    assert_eq!(term_bits(engine.column_terms(&mut work)), term_bits(terms));
                } else {
                    assert!(early.is_none());
                    assert_eq!(column.diameter, 1.0);
                    deaths.push(pivot.diameter);
                }
                let actual = engine.reduce_column(column, dim, &mut work, claimed, get);
                assert_eq!(actual.map(bits), Some(bits(pivot)));
                assert_eq!(term_bits(engine.column_terms(&mut work)), term_bits(terms));
            }
            owners.insert(
                engine.ops.index(pivot),
                (engine.ops.coeff(pivot), column, terms.to_vec()),
            );
        }
        deaths.sort_unstable_by(f64::total_cmp);
        assert_eq!(deaths.pop(), Some(3.0));
        assert_eq!(deaths, vec![2.0; (1 << (dim + 1)) - 1]);
    }
}
