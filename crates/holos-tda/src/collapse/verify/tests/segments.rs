use std::collections::BTreeMap;

use crate::collapse::verify::VerifyError;
use crate::collapse::verify::witness::check_witnesses;

fn check_segments(
    births: [f64; 4],
    links: &[(usize, usize, f64)],
    segments: &[(f64, usize)],
) -> Result<(), VerifyError> {
    let mut adj = vec![BTreeMap::new(); 6];
    let mut insert = |u: usize, v: usize, value| {
        adj[u].insert(v, value);
        adj[v].insert(u, value);
    };
    insert(0, 1, 1.0);
    for (index, birth) in births.into_iter().enumerate() {
        insert(0, index + 2, birth);
        insert(1, index + 2, birth);
    }
    for &(u, v, distance) in links {
        insert(u, v, distance);
    }
    check_witnesses(&adj, adj.len(), 3.0, 7, (0, 1, 1.0), segments)
}

#[test]
fn reports_the_earliest_failure_then_the_smallest_vertex() {
    let births = [1.0, 3.0, 2.0, 2.0];
    let links = [(2, 4, 3.0), (2, 5, 3.0)];
    let segments = [(1.0, 2), (3.0, 0)];
    for trace in [&segments[..1], &segments[..]] {
        let error = check_segments(births, &links, trace).unwrap_err();
        assert_eq!(error.step, Some(7));
        assert_eq!(
            error.message,
            "apex 2 does not dominate at critical value 2: f(2, 4) = 3"
        );
    }
    let error = check_segments(births, &links, &[(1.0, 2), (2.5, 0)]).unwrap_err();
    assert_eq!(
        error.message,
        "witness segment start 2.5 is not a critical value of the current graph"
    );
}

#[test]
fn checks_the_new_apex_at_the_boundary_and_the_old_one_until_then() {
    let births = [1.0, 1.0, 2.0, 3.0];
    let links = [(2, 3, 1.0), (2, 4, 2.0), (3, 4, 3.0), (3, 5, 3.0)];
    assert_eq!(
        check_segments(births, &links, &[(1.0, 2), (3.0, 3)]),
        Ok(())
    );
    let error = check_segments(births, &links, &[(1.0, 2)]).unwrap_err();
    assert_eq!(
        error.message,
        "apex 2 does not dominate at critical value 3: f(2, 5) = inf"
    );
    let error = check_segments(births, &links, &[(1.0, 3)]).unwrap_err();
    assert_eq!(
        error.message,
        "apex 3 is not the first dominating vertex at 1: vertex 2 also dominates"
    );
}
