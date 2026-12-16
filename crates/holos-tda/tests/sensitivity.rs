use holos_tda::{
    Bar, Diagram, DirectionalBar, GraphFactorization, RipsParams, SparseDistanceMatrix,
    rips_directional_sparse, rips_persistence_sparse,
};

type Motion = (usize, usize, f64, f64);

fn at_time(rows: &[DirectionalBar], t: f64) -> Vec<Bar> {
    let mut diagram = Diagram::default();
    for row in rows {
        let mut bar = row.bar;
        bar.birth += t * row.birth_velocity;
        if let Some(v) = row.death_velocity {
            bar.death += t * v;
        }
        if bar.death > bar.birth {
            diagram.bars.push(bar);
        }
    }
    diagram.canonicalize();
    diagram.bars
}

fn check(n: usize, edges: &[Motion], params: &RipsParams) -> Vec<DirectionalBar> {
    let rows = rips_directional_sparse(n, edges, params).unwrap();
    for t in [0.0, 1.0 / 16.0, 1.0 / 8.0] {
        let moved: Vec<_> = edges
            .iter()
            .map(|&(u, v, w, s)| (u, v, w + t * s))
            .collect();
        let graph = SparseDistanceMatrix::from_triplets(n, &moved).unwrap();
        let actual = rips_persistence_sparse(&graph, params).unwrap();
        assert_eq!(at_time(&rows, t), actual.bars);
    }
    rows
}

fn h1_limits(rows: &[DirectionalBar]) -> Vec<(f64, f64, f64, Option<f64>)> {
    rows.iter()
        .filter(|row| row.bar.dim == 1)
        .map(|row| {
            (
                row.bar.birth,
                row.bar.death,
                row.birth_velocity,
                row.death_velocity,
            )
        })
        .collect()
}

#[test]
fn a_zero_edge_can_open_an_h0_bar() {
    let edges = [(0, 1, -0.0, 3.0), (1, 2, -0.0, -0.0)];
    let rows = check(3, &edges, &RipsParams::new(0));
    assert_eq!(rows.len(), 2);
    assert_eq!((rows[0].bar.birth, rows[0].bar.death), (0.0, 0.0));
    assert_eq!(rows[0].birth_velocity, 0.0);
    assert_eq!(rows[0].death_velocity, Some(3.0));
    assert!(rows[1].bar.is_essential());
    assert_eq!(rows[1].death_velocity, None);
}

#[test]
fn a_loop_can_open_inside_a_tie() {
    let edges = [
        (0, 1, 1.0, 0.0),
        (1, 2, 1.0, 0.0),
        (2, 3, 1.0, 0.0),
        (0, 3, 1.0, 1.0),
        (0, 2, 1.0, 2.0),
        (1, 3, 1.0, 3.0),
    ];
    for modulus in [2, 3, 5] {
        let params = RipsParams::new(1).with_modulus(modulus);
        let rows = check(4, &edges, &params);
        assert_eq!(h1_limits(&rows), [(1.0, 1.0, 1.0, Some(2.0))]);
        let collapsed = params.with_edge_collapse();
        assert_eq!(
            rips_directional_sparse(4, &edges, &collapsed).unwrap(),
            rows
        );
    }
}

#[test]
fn tied_births_sort_by_velocity_before_death() {
    let edges = [
        (0, 1, 1.0, 0.0),
        (1, 2, 1.0, 0.0),
        (2, 3, 1.0, 0.0),
        (0, 3, 1.0, 2.0),
        (0, 2, 2.0, -1.0),
        (4, 5, 1.0, 0.0),
        (5, 6, 1.0, 0.0),
        (6, 7, 1.0, 0.0),
        (4, 7, 1.0, 1.0),
        (4, 6, 3.0, 0.0),
    ];
    let params = RipsParams::new(1)
        .with_modulus(3)
        .with_factorization(GraphFactorization::Force);
    let rows = check(8, &edges, &params);
    assert_eq!(
        h1_limits(&rows),
        [(1.0, 3.0, 1.0, Some(0.0)), (1.0, 2.0, 2.0, Some(-1.0))]
    );
}

#[test]
fn cutoff_keeps_stationary_and_inward_edges() {
    let edges = [
        (0, 1, 1.0, 0.0),
        (1, 2, 1.0, 0.0),
        (2, 3, 2.0, -1.0),
        (0, 3, 2.0, -2.0),
        (0, 2, 3.0, -1.0),
        (3, 4, 2.0, 0.0),
    ];
    let params = RipsParams::new(1).with_threshold(2.0);
    let rows = check(5, &edges, &params);
    assert_eq!(h1_limits(&rows), [(2.0, f64::INFINITY, -1.0, None)]);
}

#[test]
fn rejects_invalid_edges_even_when_excluded() {
    let params = RipsParams::new(1).with_threshold(2.0);
    for edge in [
        (0, 1, f64::INFINITY, 0.0),
        (0, 1, 3.0, f64::NAN),
        (0, 1, -1.0, 0.0),
        (0, 1, 0.0, -1.0),
        (0, 1, 2.0, 1.0),
        (0, 2, 3.0, 0.0),
        (1, 1, 3.0, 0.0),
    ] {
        assert!(
            rips_directional_sparse(2, &[edge], &params).is_err(),
            "{edge:?}"
        );
    }
    let duplicate = [(0, 1, 3.0, 0.0), (1, 0, 3.0, 0.0)];
    assert!(rips_directional_sparse(2, &duplicate, &params).is_err());
}

#[test]
fn octahedral_void_opens_at_a_scale_too_large_for_a_numerical_step() {
    // The stationary edges form the octahedron. The opposite pairs fill it.
    let speed = f64::from_bits(1);
    let mut edges = Vec::new();
    for v in 1..6 {
        for u in 0..v {
            let velocity = if u / 2 == v / 2 { speed } else { 0.0 };
            edges.push((u, v, f64::MAX, velocity));
        }
    }
    let params = RipsParams::new(2)
        .with_modulus(3)
        .with_threshold(f64::INFINITY);
    let rows = rips_directional_sparse(6, &edges, &params).unwrap();
    let h2: Vec<_> = rows.iter().filter(|row| row.bar.dim == 2).collect();
    assert_eq!(h2.len(), 1);
    assert_eq!((h2[0].bar.birth, h2[0].bar.death), (f64::MAX, f64::MAX));
    assert_eq!(h2[0].birth_velocity, 0.0);
    assert_eq!(h2[0].death_velocity, Some(speed));
}
