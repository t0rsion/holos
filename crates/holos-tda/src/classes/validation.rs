use std::collections::VecDeque;

use rustc_hash::FxHashMap;

use crate::{Error, Result, SparseDistanceMatrix};

use super::model::{Cocycle, CocycleTerm};

/// Check that an H1 cocycle is canonical, closed, and nontrivial at its
/// declared scale.
pub fn validate_h1_cocycle(matrix: &SparseDistanceMatrix, cocycle: &Cocycle) -> Result<()> {
    let coefficients = checked_cocycle_terms(matrix, cocycle)?;
    let edges = matrix
        .edges()
        .filter(|&(_, _, value)| value <= cocycle.scale)
        .map(|(u, v, _)| (u, v));
    let adjacency = adjacency(matrix.len(), edges);
    let active_edges = adjacency.iter().map(Vec::len).sum::<usize>() / 2;
    let modulus = u64::from(cocycle.modulus);
    check_triangle_closure(&adjacency, active_edges, &coefficients, modulus)?;
    reject_coboundary(is_vertex_coboundary(&adjacency, &coefficients, modulus))
}

pub(super) fn reject_coboundary(is_zero: bool) -> Result<()> {
    if is_zero {
        return Err(Error::InvalidInput(
            "cocycle is a vertex coboundary at its scale".into(),
        ));
    }
    Ok(())
}

fn check_cocycle_header(cocycle: &Cocycle) -> Result<()> {
    crate::solver::validate_modulus(cocycle.modulus)?;
    if !cocycle.scale.is_finite() || cocycle.scale < 0.0 {
        return Err(Error::InvalidInput(format!(
            "cocycle scale must be finite and non-negative, got {}",
            cocycle.scale
        )));
    }
    if cocycle.terms.is_empty() {
        return Err(Error::InvalidInput("cocycle has no terms".into()));
    }
    if cocycle.terms[0].coefficient != 1 {
        return Err(Error::InvalidInput(
            "cocycle first coefficient must be one".into(),
        ));
    }
    Ok(())
}

pub(super) fn checked_cocycle_terms(
    matrix: &SparseDistanceMatrix,
    cocycle: &Cocycle,
) -> Result<FxHashMap<(usize, usize), u64>> {
    check_cocycle_header(cocycle)?;
    let mut coefficients: FxHashMap<(usize, usize), u64> = FxHashMap::default();
    let mut previous = None;
    for (index, term) in cocycle.terms.iter().enumerate() {
        check_cocycle_term(matrix, cocycle, index, term, previous)?;
        coefficients.insert((term.u, term.v), term.coefficient as u64);
        previous = Some((term.u, term.v));
    }
    Ok(coefficients)
}

fn check_cocycle_term(
    matrix: &SparseDistanceMatrix,
    cocycle: &Cocycle,
    index: usize,
    term: &CocycleTerm,
    previous: Option<(usize, usize)>,
) -> Result<()> {
    if term.u >= term.v || term.v >= matrix.len() {
        return Err(Error::InvalidInput(format!(
            "cocycle term {index} has invalid edge ({}, {})",
            term.u, term.v
        )));
    }
    if term.coefficient == 0 || term.coefficient >= cocycle.modulus {
        return Err(Error::InvalidInput(format!(
            "cocycle term {index} has coefficient {} outside 1..{}",
            term.coefficient, cocycle.modulus
        )));
    }
    if previous.is_some_and(|edge| edge >= (term.u, term.v)) {
        return Err(Error::InvalidInput(
            "cocycle terms are not in strict endpoint order".into(),
        ));
    }
    let distance = matrix.get(term.u, term.v);
    if !distance.is_finite() || distance > cocycle.scale {
        return Err(Error::InvalidInput(format!(
            "cocycle term ({}, {}) is absent at scale {}",
            term.u, term.v, cocycle.scale
        )));
    }
    Ok(())
}

pub(super) fn adjacency(
    vertex_count: usize,
    ordered_edges: impl Iterator<Item = (usize, usize)>,
) -> Vec<Vec<usize>> {
    let mut adjacency = vec![Vec::new(); vertex_count];
    // Each list receives its lower neighbors first, in ascending order.
    for (u, v) in ordered_edges {
        adjacency[u].push(v);
        adjacency[v].push(u);
    }
    adjacency
}

pub(super) fn check_triangle_closure(
    adjacency: &[Vec<usize>],
    active_edges: usize,
    coefficients: &FxHashMap<(usize, usize), u64>,
    modulus: u64,
) -> Result<()> {
    let failure = if coefficients.len() > active_edges / 3 {
        crate::distances::triangles(adjacency)
            .find(|&triangle| !triangle_is_closed(coefficients, modulus, triangle))
    } else {
        first_supported_triangle_failure(adjacency, coefficients, modulus)
    };
    if let Some([u, v, w]) = failure {
        return Err(Error::InvalidInput(format!(
            "cocycle is not closed on triangle ({u}, {v}, {w})"
        )));
    }
    Ok(())
}

fn first_supported_triangle_failure(
    adjacency: &[Vec<usize>],
    coefficients: &FxHashMap<(usize, usize), u64>,
    modulus: u64,
) -> Option<[usize; 3]> {
    // Each failed triangle contains a support edge. For a fixed edge,
    // its triangles are in lexicographic order by their third vertex.
    coefficients
        .keys()
        .filter_map(|&(u, v)| {
            let (a, b) = (&adjacency[u], &adjacency[v]);
            let (short, long) = if a.len() <= b.len() { (a, b) } else { (b, a) };
            let failure_at = |&w| {
                let mut triangle = [u, v, w];
                triangle.sort_unstable();
                (!triangle_is_closed(coefficients, modulus, triangle)).then_some(triangle)
            };
            let probe_cost = short.len().saturating_mul(long.len().ilog2() as usize + 1);
            if probe_cost < long.len() {
                short
                    .iter()
                    .filter(|w| long.binary_search(w).is_ok())
                    .find_map(failure_at)
            } else {
                crate::distances::intersect_by_key(short, long, |&w| w)
                    .find_map(|(w, _)| failure_at(w))
            }
        })
        .min()
}

fn triangle_is_closed(
    coefficients: &FxHashMap<(usize, usize), u64>,
    modulus: u64,
    [u, v, w]: [usize; 3],
) -> bool {
    let uv = coefficient(coefficients, u, v);
    let uw = coefficient(coefficients, u, w);
    let vw = coefficient(coefficients, v, w);
    (uv + vw + modulus - uw) % modulus == 0
}

pub(super) fn coefficient(
    coefficients: &FxHashMap<(usize, usize), u64>,
    u: usize,
    v: usize,
) -> u64 {
    *coefficients.get(&(u, v)).unwrap_or(&0)
}

pub(super) fn oriented_coefficient(
    coefficients: &FxHashMap<(usize, usize), u64>,
    from: usize,
    to: usize,
    modulus: u64,
) -> u64 {
    if from < to {
        coefficient(coefficients, from, to)
    } else {
        let value = coefficient(coefficients, to, from);
        if value == 0 { 0 } else { modulus - value }
    }
}

fn is_vertex_coboundary(
    adjacency: &[Vec<usize>],
    coefficients: &FxHashMap<(usize, usize), u64>,
    modulus: u64,
) -> bool {
    let mut potential = vec![None; adjacency.len()];
    let mut queue = VecDeque::new();
    for root in 0..adjacency.len() {
        if potential[root].is_some() {
            continue;
        }
        potential[root] = Some(0u64);
        queue.push_back(root);
        while let Some(u) = queue.pop_front() {
            let base = potential[u].expect("queued vertex has a potential");
            for &v in &adjacency[u] {
                let expected = (base + oriented_coefficient(coefficients, u, v, modulus)) % modulus;
                match potential[v] {
                    None => {
                        potential[v] = Some(expected);
                        queue.push_back(v);
                    }
                    Some(value) if value != expected => return false,
                    Some(_) => {}
                }
            }
        }
    }
    true
}
