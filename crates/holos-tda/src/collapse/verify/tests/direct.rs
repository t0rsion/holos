use std::collections::BTreeMap;

use crate::collapse::verify::witness::check_witnesses;

type Graph = [[f64; 5]; 5];
const LEVELS: [f64; 3] = [1.0, 2.0, 3.0];

// Vertex 0 reaches every other vertex at level 1. Each of the six
// remaining pairs has one of three levels or is absent.
fn graph(mut code: usize) -> Graph {
    let mut distances = [[1.0; 5]; 5];
    for (u, v) in [(1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)] {
        let value = [1.0, 2.0, 3.0, f64::INFINITY][code % 4];
        code /= 4;
        distances[u][v] = value;
        distances[v][u] = value;
    }
    distances
}

fn adjacency<const N: usize>(distances: &[[f64; N]; N]) -> Vec<BTreeMap<usize, f64>> {
    distances
        .iter()
        .enumerate()
        .map(|(u, row)| {
            row.iter()
                .copied()
                .enumerate()
                .filter(|&(v, d)| u != v && d.is_finite())
                .collect()
        })
        .collect()
}

fn direct(distances: &Graph) -> Option<Vec<(f64, usize)>> {
    let mut trace = Vec::new();
    for level in LEVELS {
        let active = |v: usize| distances[1][v] <= level;
        let dominates = |v: usize| {
            active(v) && (2..5).all(|x| !active(x) || x == v || distances[v][x] <= level)
        };
        if trace.last().is_some_and(|&(_, v)| dominates(v)) {
            continue;
        }
        let apex = (2..5).find(|&v| dominates(v))?;
        trace.push((level, apex));
    }
    Some(trace)
}

// At each level a claim can omit the start or name any of the three vertices.
fn claims() -> Vec<Vec<(f64, usize)>> {
    let mut traces = vec![Vec::new()];
    for level in LEVELS {
        for i in 0..traces.len() {
            for apex in 2..5 {
                let mut trace = traces[i].clone();
                trace.push((level, apex));
                traces.push(trace);
            }
        }
    }
    traces
}

#[test]
fn accepts_exactly_the_trace_from_testing_every_level() {
    let claims = claims();
    for code in 0..4usize.pow(6) {
        let distances = graph(code);
        let adj = adjacency(&distances);
        let expected = direct(&distances);
        for claim in &claims {
            let checked = check_witnesses(&adj, 5, 3.0, 7, (0, 1, 1.0), claim);
            assert_eq!(
                checked.is_ok(),
                expected.as_ref() == Some(claim),
                "graph {distances:?}, claim {claim:?}, expected {expected:?}, got {checked:?}"
            );
        }
    }
}

#[test]
fn a_previous_apex_can_return_after_missing_one_level() {
    let mut distances = [[1.0; 6]; 6];
    for (u, v, d) in [(1, 4, 2.0), (1, 5, 3.0), (2, 4, 3.0), (3, 5, f64::INFINITY)] {
        distances[u][v] = d;
        distances[v][u] = d;
    }
    let adj = adjacency(&distances);
    let check = |claim: &[(f64, usize)]| check_witnesses(&adj, 6, 3.0, 7, (0, 1, 1.0), claim);
    assert_eq!(check(&[(1.0, 2), (2.0, 3), (3.0, 2)]), Ok(()));
    let error = check(&[(1.0, 2), (3.0, 2)]).unwrap_err();
    assert_eq!(error.step, Some(7));
    assert_eq!(
        error.message,
        "apex 2 does not dominate at critical value 2: f(2, 4) = 3"
    );
}
