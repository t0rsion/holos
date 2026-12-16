//! Stop H1 at a lower cutoff when later edges cannot change the diagram.

use super::routing::{graph_routes, pair_count};
use crate::{
    DenseStorage, Diagram, DistanceMatrix, GraphFactorization, Result, RipsParams,
    SparseDistanceMatrix,
};
use crate::{
    distances::{Distances, FlatPoints, LowerTriangle},
    solver,
};

pub(super) fn ordinary_h1(params: &RipsParams) -> bool {
    params.max_dim == 1
        && params.dense_storage == DenseStorage::Auto
        && params.factorization == GraphFactorization::Off
        && params.use_apparent_pairs
        && params.use_adjacency_rows
        && params.use_emergent_pairs
        && params.use_clearing
}

pub(crate) fn try_cloud_prefix(
    cloud: &FlatPoints<'_>,
    params: &RipsParams,
) -> Result<Option<Diagram>> {
    let n = cloud.len();
    if n < 1024
        || params.threshold.is_some()
        || !ordinary_h1(params)
        || !super::points::automatic(cloud.dimensions(), params)
    {
        return Ok(None);
    }
    solver::validate_params(params)?;
    solver::check_indices(n, params)?;
    // Bound both the graph and the distance queries spent on a failed trial.
    let pairs = n.saturating_mul(n - 1) / 2;
    let edges = (pairs / 12).min(n.saturating_mul(128));
    // Every scale at or above a finite enclosing radius has a cone point.
    // An infinite enclosing radius admits every finite edge.
    let Some((graph, through)) = cloud.h1_prefix(edges, pairs / 3)? else {
        return Ok(None);
    };
    solve_prefix(&graph, params, through)
}

pub(super) fn try_h1_prefix(
    dist: &impl LowerTriangle,
    params: &RipsParams,
    threshold: f64,
    edges: usize,
) -> Result<Option<Diagram>> {
    let Some((graph, through)) = h1_graph(dist, params, threshold, edges, |_, _| {})? else {
        return Ok(None);
    };
    solve_prefix(&graph, params, through)
}

/// A sparse copy uses 24 bytes per edge. The compact matrix holds each
/// pair in eight bytes. Below 256 vertices, try a shorter prefix only to
/// avoid a sparse copy, and only if half the edges justify bit rows.
pub(super) fn prefer_compact(n: usize, edges: usize, params: &RipsParams) -> bool {
    ordinary_h1(params)
        && 3 * edges as u128 > pair_count(n)
        && (n >= 256 || graph_routes(n, edges) && crate::reduce::use_triangle_rows(n, edges / 2))
}

pub(super) fn try_compact_prefix(
    dist: &DistanceMatrix,
    params: &RipsParams,
    threshold: f64,
    edges: usize,
) -> Result<Option<Diagram>> {
    // Avoid a second sort unless the trial can omit a quarter of the keys.
    if !threshold.is_finite() {
        return Ok(None);
    }
    let through = threshold / 1.5;
    let kept = dist.count_edges_at(through);
    if kept == 0
        || kept > edges - edges / 4
        || !prefix_candidate(dist, through, threshold, edges - kept)
    {
        return Ok(None);
    }
    solve_prefix(dist, params, through)
}

// Look for a cycle that survives the trial cutoff over every field.
// The boundary consists of the vertices at graph distance two from zero.
// Join two boundary vertices if they share a triangle with a neighbor of
// zero. Only the first boundary component is tested.
fn crossing_cycle(rows: &crate::adjacency::Rows, n: usize) -> bool {
    let star = rows.row(0);
    let boundary = |u: usize| star[u / 64] & (1 << (u % 64)) == 0 && rows.has_common_neighbor(0, u);
    let mut outside = (1..n).filter(|&u| boundary(u));
    let Some(start) = outside.next() else {
        return false;
    };
    let mut remaining = vec![0u64; star.len()];
    for v in outside {
        remaining[v / 64] |= 1 << (v % 64);
    }

    // Limit triangle tests to n squared word comparisons. An incomplete
    // search cannot certify that two vertices lie in different components.
    let mut scans = n.saturating_mul(n) / star.len();
    flood(rows, start, &mut remaining, |u, v| {
        if scans == 0 {
            return false;
        }
        scans -= 1;
        meets_star(rows.row(u), rows.row(v), star)
    });
    if scans == 0 || remaining.iter().all(|&word| word == 0) {
        return false;
    }
    // Orient crossings from the star to this component. Each triangle
    // uses zero or two such edges with opposite signs. An outside path
    // to another component closes through the star with pairing one.
    let mut unseen: Vec<_> = star.iter().map(|word| !word).collect();
    unseen[0] &= !1;
    flood(rows, start, &mut unseen, |_, _| true);
    remaining.iter().zip(unseen).any(|(a, b)| a & !b != 0)
}

fn flood(
    rows: &crate::adjacency::Rows,
    start: usize,
    unseen: &mut [u64],
    mut allow: impl FnMut(usize, usize) -> bool,
) {
    let mut pending = vec![start];
    unseen[start / 64] &= !(1 << (start % 64));
    while let Some(u) = pending.pop() {
        for (k, &word) in rows.row(u).iter().enumerate() {
            let mut next = word & unseen[k];
            while next != 0 {
                let v = k * 64 + next.trailing_zeros() as usize;
                if allow(u, v) {
                    unseen[k] &= !(1 << (v % 64));
                    pending.push(v);
                }
                next &= next - 1;
            }
        }
    }
}

fn meets_star(u: &[u64], v: &[u64], star: &[u64]) -> bool {
    u.iter()
        .zip(v)
        .zip(star)
        .any(|((&a, &b), &s)| a & b & s != 0)
}

// A detected cycle rules out the trial. Otherwise, require a triangle
// with two strictly shorter edges for each omitted edge.
fn prefix_candidate(dist: &DistanceMatrix, through: f64, threshold: f64, omitted: usize) -> bool {
    let mut rows = crate::adjacency::Rows::new(dist.len());
    for (v, u, _) in dist.edges_at(through) {
        rows.set(u, v);
    }
    if crossing_cycle(&rows, dist.len()) {
        return false;
    }
    let mut probes = omitted.saturating_mul(8);
    for (v, u, d) in dist.edges_at(threshold) {
        if d <= through || rows.has_common_neighbor(u, v) {
            continue;
        }
        if !shorter_path(dist, u, v, d, &mut probes) {
            return false;
        }
    }
    true
}

// The two shorter edges may themselves lie above the trial cutoff.
fn shorter_path(dist: &DistanceMatrix, u: usize, v: usize, d: f64, probes: &mut usize) -> bool {
    for w in 0..dist.len().min(*probes) {
        *probes -= 1;
        if dist.get(u, w) < d && dist.get(v, w) < d {
            return true;
        }
    }
    false
}

/// For each later edge, report its weight and an upper bound on the
/// two shorter edges in a triangle that contains it.
pub(crate) fn h1_graph(
    dist: &impl LowerTriangle,
    params: &RipsParams,
    threshold: f64,
    edges: usize,
    witness: impl FnMut(f64, f64),
) -> Result<Option<(SparseDistanceMatrix, f64)>> {
    if !ordinary_h1(params) || !threshold.is_finite() || edges / 16 < dist.len() {
        return Ok(None);
    }
    let (through, kept) = prefix_size(dist, threshold, edges);
    if kept == 0 || kept > edges / 8 || !graph_routes(dist.len(), kept) {
        return Ok(None);
    }
    let graph = dist.graph_at(through)?;
    let probes = (edges - kept).saturating_mul(8);
    let covered = triangles_cover_tail(dist, &graph, through, threshold, probes, witness);
    Ok(covered.then_some((graph, through)))
}

// The cutoff only limits speculative work. On a sparse prefix a larger
// cutoff can fill cycles. On a dense one a smaller graph can fit the budget.
fn prefix_size(dist: &impl LowerTriangle, threshold: f64, edges: usize) -> (f64, usize) {
    let third = threshold / 3.0;
    let kept = dist.count_edges_at(third);
    let through = if kept > edges / 10 {
        threshold / 4.0
    } else if kept < edges / 32 {
        threshold / 2.0
    } else {
        return (third, kept);
    };
    (through, dist.count_edges_at(through))
}

fn solve_prefix(
    graph: &(impl crate::distances::Distances + Sync),
    params: &RipsParams,
    through: f64,
) -> Result<Option<Diagram>> {
    let inner = params.clone().with_threshold(through);
    let diagram = solver::compute(graph, &inner)?;
    // Later triangles can still kill a class that survives the prefix.
    let complete = !diagram.in_dim(1).any(|bar| bar.is_essential());
    Ok(complete.then_some(diagram))
}

/// Each omitted edge must bound a triangle with two strictly shorter edges.
/// At its level the edge joins vertices already connected by that path.
/// Replacing it by the path preserves the homology class of any cycle.
/// Thus H0 stays fixed and the map on H1 is surjective at every later level.
fn triangles_cover_tail(
    dist: &impl LowerTriangle,
    graph: &SparseDistanceMatrix,
    through: f64,
    threshold: f64,
    mut probes: usize,
    mut witness: impl FnMut(f64, f64),
) -> bool {
    let last = graph.max_distance();
    'edge: for (v, u, d) in dist.edges_at(threshold) {
        if d <= through {
            continue;
        }
        for (a, b) in [(u, v), (v, u)] {
            for (w, _) in graph.neighbors(a) {
                if probes == 0 {
                    return false;
                }
                probes -= 1;
                let other = dist.get(b, w);
                if other < d {
                    witness(d, other.max(last));
                    continue 'edge;
                }
            }
        }
        return false;
    }
    true
}

#[cfg(test)]
mod tests {
    use super::{triangles_cover_tail, try_h1_prefix};
    use crate::{Bar, Diagram, DistanceMatrix, Engine, RipsParams, rips_persistence};

    fn matrix(n: usize, mut weight: impl FnMut(usize, usize) -> f64) -> DistanceMatrix {
        let mut data = Vec::new();
        for v in 1..n {
            for u in 0..v {
                data.push(weight(u, v));
            }
        }
        DistanceMatrix::from_condensed(data).unwrap()
    }

    fn check(dist: &DistanceMatrix, modulus: u32, accepts: bool) -> Diagram {
        let params = RipsParams::new(1)
            .with_threshold(3.0)
            .with_modulus(modulus)
            .with_threads(2);
        let trial = try_h1_prefix(dist, &params, 3.0, dist.count_edges_at(3.0)).unwrap();
        assert_eq!(trial.is_some(), accepts);
        let auto = rips_persistence(dist, &params).unwrap();
        let mut reference = params.with_engine(Engine::Dense).with_threads(1);
        reference.use_adjacency_rows = false;
        let full = rips_persistence(dist, &reference).unwrap();
        let key = |b: &Bar| (b.dim, b.birth.to_bits(), b.death.to_bits());
        let bits = |d: &Diagram| d.bars.iter().map(key).collect::<Vec<_>>();
        for diagram in trial.iter().chain([&auto]) {
            assert_eq!(bits(diagram), bits(&full), "modulus {modulus}");
        }
        auto
    }

    #[test]
    fn a_square_must_die_by_the_cutoff() {
        let below_three = f64::from_bits(3.0f64.to_bits() - 1);
        for diagonal in [1.0, 2.0, below_three] {
            let dist = matrix(40, |u, v| match (u, v) {
                (0, 1) | (1, 2) | (2, 3) | (0, 3) => 0.5,
                (0, 2) => diagonal,
                (0, _) => 1.0,
                _ => 3.0,
            });
            let graph = dist.to_sparse_at(1.0).unwrap();
            assert!(triangles_cover_tail(
                &dist,
                &graph,
                1.0,
                3.0,
                usize::MAX,
                |_, _| {}
            ));
            assert!(!triangles_cover_tail(&dist, &graph, 1.0, 3.0, 0, |_, _| {}));
            let diagram = check(&dist, 3, diagonal <= 1.0);
            let bars = diagram.in_dim(1).map(|b| (b.birth, b.death));
            assert!(bars.eq([(0.5, diagonal)]));
        }
    }

    #[test]
    fn tied_edges_cannot_witness_each_other() {
        let dist = matrix(40, |u, v| match (u, v) {
            (0, 1..=19) | (20, _) => 1.0,
            _ => 3.0,
        });
        let graph = dist.to_sparse_at(1.0).unwrap();
        assert!(!triangles_cover_tail(
            &dist,
            &graph,
            1.0,
            3.0,
            usize::MAX,
            |_, _| {}
        ));
        let diagram = check(&dist, 2, false);
        assert_eq!(diagram.in_dim(0).filter(|b| b.death == 3.0).count(), 1);
    }

    #[test]
    fn parallel_prefix_falls_back_when_one_of_32_squares_survives() {
        for diagonal in [1.0, 2.0] {
            let dist = matrix(97, |u, v| match (u, v) {
                (0, 2) => diagonal,
                (0, _) if v % 3 == 2 => 1.0,
                (0, _) => 0.5,
                _ if u % 3 != 0 && v == u + 1 => 0.5,
                _ => 3.0,
            });
            let diagram = check(&dist, 3, diagonal == 1.0);
            assert_eq!(diagram.in_dim(1).count(), 32);
        }
    }

    #[test]
    fn nonmetric_graphs_match_dense_reduction_across_fields() {
        let weights = [0.0, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0, f64::INFINITY];
        let mut state = 0x17e2_a90c_4b65_d381u64;
        for case in 0..6 {
            let hub = case % 2 == 0;
            let dist = matrix(40, |u, v| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                // The trial needs at least 16n edges through 3 and at most a tenth through 1.
                match (u, v) {
                    (_, 39) => f64::INFINITY,
                    (0, _) if hub => 1.0,
                    (_, 1..=8) => weights[state as usize % weights.len()],
                    _ => 2.0 + (state & 1) as f64,
                }
            });
            for modulus in [2, 3, 32749] {
                check(&dist, modulus, hub);
            }
        }
    }

    #[test]
    fn compact_prefix_requires_shorter_paths_and_no_survivors() {
        for (diagonal, isolated) in [(1.5, false), (2.5, false), (1.5, true)] {
            let dist = matrix(260, |u, v| match (u, v) {
                (_, 259) if isolated => 3.0,
                (0, 1) | (1, 2) | (2, 3) | (0, 3) => 0.5,
                (0, 2) => diagonal,
                (0, _) => 1.5,
                (4.., _) if u / 64 == v / 64 => 1.25 + (260 * u + v) as f64 * 1e-6,
                _ => 2.75 + (260 * u + v) as f64 * 1e-6,
            });
            let edges = dist.count_edges_at(3.0);
            let omitted = edges - dist.count_edges_at(2.0);
            assert_eq!(super::prefix_candidate(&dist, 2.0, 3.0, omitted), !isolated);
            let trial = super::try_compact_prefix(&dist, &RipsParams::new(1), 3.0, edges).unwrap();
            assert_eq!(trial.is_some(), diagonal <= 2.0 && !isolated);
            for prime in [2, 3, 32749] {
                let actual = check(&dist, prime, false);
                let bars = actual.in_dim(1).map(|b| (b.birth, b.death));
                assert!(bars.eq([(0.5, diagonal)]));
            }
        }
    }

    #[test]
    fn compact_trial_keeps_bridges_and_late_square_deaths() {
        for (diagonal, bridge) in [(1.5, false), (2.5, false), (1.5, true)] {
            let dist = matrix(129, |u, v| match (u, v) {
                (0, 1) | (1, 2) | (2, 3) | (0, 3) => 0.5,
                (0, 2) => diagonal,
                (0..=3, _) => f64::INFINITY,
                (4, 128) if bridge => 3.0,
                (4, _) | (_, 5..=68) => 1.25 + (129 * u + v) as f64 * 1e-6,
                (_, 69..=100) => 2.75 + (129 * u + v) as f64 * 1e-6,
                _ => f64::INFINITY,
            });
            let edges = dist.count_edges_at(3.0);
            let kept = dist.count_edges_at(2.0);
            assert!(super::prefer_compact(
                dist.len(),
                edges,
                &RipsParams::new(1)
            ));
            assert!(kept <= edges - edges / 4);
            assert_eq!(
                super::prefix_candidate(&dist, 2.0, 3.0, edges - kept),
                !bridge
            );
            let trial = super::try_compact_prefix(&dist, &RipsParams::new(1), 3.0, edges).unwrap();
            assert_eq!(trial.is_some(), diagonal <= 2.0 && !bridge);
            for p in [2, 3, 32749] {
                let diagram = check(&dist, p, false);
                let loops = diagram.in_dim(1).map(|bar| (bar.birth, bar.death));
                assert!(loops.eq([(0.5, diagonal)]));
            }
        }
    }

    #[test]
    fn a_late_edge_can_close_a_path_into_a_new_loop() {
        for death in [2.75, f64::INFINITY] {
            let dist = matrix(129, |u, v| match (u, v) {
                (0, 1) | (1, 2) | (2, 3) => 1.0,
                (0, 3) => 2.5,
                (0, 2) => death,
                (0..=3, _) => f64::INFINITY,
                (4, _) => 1.0,
                (_, 5..=100) => 3.0,
                _ => f64::INFINITY,
            });
            let edges = dist.count_edges_at(3.0);
            let omitted = edges - dist.count_edges_at(2.0);
            assert!(!super::prefix_candidate(&dist, 2.0, 3.0, omitted));
            for p in [2, 3, 32749] {
                let diagram = check(&dist, p, false);
                let loops = diagram.in_dim(1).map(|bar| (bar.birth, bar.death));
                assert!(loops.eq([(2.5, death)]));
            }
        }
    }

    #[test]
    fn a_five_cycle_can_rule_out_the_trial_before_reduction() {
        let dist = matrix(129, |u, v| match (u, v) {
            (0, 1) | (1, 63) | (64, 128) | (0, 128) => 1.0,
            (63, 64) => 2.0,
            (0 | 1 | 63 | 64, 1 | 63 | 64 | 128) => 3.0,
            _ => f64::INFINITY,
        });
        assert!(super::prefix_candidate(&dist, 1.0, 1.0, 0));
        assert!(!super::prefix_candidate(&dist, 2.0, 3.0, 5));
        assert!(super::prefix_candidate(&dist, 3.0, 3.0, 0));
        for p in [2, 3, 32749] {
            let bars = check(&dist, p, false);
            assert!(bars.in_dim(1).map(|b| (b.birth, b.death)).eq([(2.0, 3.0)]));
        }
    }

    #[test]
    fn a_cycle_can_cross_an_outside_path_of_two_edges() {
        let dist = matrix(6, |u, v| match (u, v) {
            (0, 5) | (0, 1) | (1, 2) | (2, 3) | (4, 5) => 1.0,
            (3, 4) => 2.0,
            (1, 3) | (3, 5) | (1, 5) => 3.0,
            _ => f64::INFINITY,
        });
        for (t, possible) in [(1.0, true), (2.0, false), (3.0, true)] {
            assert_eq!(super::prefix_candidate(&dist, t, t, 0), possible);
        }
        let bars = check(&dist, 3, false);
        assert!(bars.in_dim(1).map(|b| (b.birth, b.death)).eq([(2.0, 3.0)]));
    }

    #[test]
    fn a_later_edge_can_have_a_later_witness() {
        let dist =
            DistanceMatrix::from_condensed(vec![3.0, 1.0, 2.5, f64::INFINITY, 1.0, 1.0]).unwrap();
        assert!(super::prefix_candidate(&dist, 2.0, 3.0, 2));
        assert!(!super::prefix_candidate(&dist, 2.0, 3.0, 0));
    }
}
