use std::collections::{BTreeMap, VecDeque};

use crate::proof::Graph;
use crate::{ProofError, inverse_mod};

use super::{CocycleTerm, Sparse};

pub(super) fn canonical_basis<'a>(
    graph: &Graph,
    modulus: u32,
    scale: f64,
    cocycles: impl IntoIterator<Item = &'a [CocycleTerm]>,
    remaining_terms: &mut usize,
) -> Result<Vec<Vec<CocycleTerm>>, ProofError> {
    let modulus = u64::from(modulus);
    let active_edges: Vec<_> = graph
        .edges
        .iter()
        .filter(|edge| edge.value <= scale)
        .map(|edge| (edge.u, edge.v))
        .collect();
    let adjacency = active_adjacency(graph.vertex_count, &active_edges);
    // Row operations preserve the set of nonzero columns. Each needs at least one final term.
    let mut columns_left = *remaining_terms;
    let mut seen = (columns_left < active_edges.len()).then(|| vec![false; active_edges.len()]);
    let mut rows = BTreeMap::new();
    for cocycle in cocycles {
        let coefficients: BTreeMap<_, _> = cocycle
            .iter()
            .map(|term| ((term.u, term.v), term.coefficient as u64))
            .collect();
        let potential = gauge_potential(&adjacency, &coefficients, modulus);
        let mut row = Sparse::new();
        for (index, &(u, v)) in active_edges.iter().enumerate() {
            let original = coefficient(&coefficients, u, v);
            let adjusted = (original + potential[u] + modulus - potential[v]) % modulus;
            if adjusted == 0 {
                continue;
            }
            if let Some(seen) = &mut seen {
                if !seen[index] {
                    charge_terms(&mut columns_left, 1)?;
                    seen[index] = true;
                }
            }
            row.insert(index, adjusted);
        }
        insert_row(&mut rows, row, modulus)?;
    }
    // Later pivots can cancel terms in earlier rows.
    for row in rows.values() {
        charge_terms(remaining_terms, row.len())?;
    }
    Ok(rows
        .into_values()
        .map(|row| {
            row.into_iter()
                .map(|(index, coefficient)| {
                    let (u, v) = active_edges[index];
                    CocycleTerm {
                        u,
                        v,
                        coefficient: coefficient as u32,
                    }
                })
                .collect()
        })
        .collect())
}

fn charge_terms(remaining: &mut usize, count: usize) -> Result<(), ProofError> {
    *remaining = remaining
        .checked_sub(count)
        .ok_or_else(|| ProofError::new("replay basis terms exceed the limit"))?;
    Ok(())
}

fn insert_row(
    rows: &mut BTreeMap<usize, Sparse>,
    mut row: Sparse,
    modulus: u64,
) -> Result<(), ProofError> {
    for (&pivot, existing) in rows.iter() {
        if let Some(&coefficient) = row.get(&pivot) {
            add_scaled_row(&mut row, existing, modulus - coefficient, modulus);
        }
    }
    let Some((&pivot, &coefficient)) = row.first_key_value() else {
        return Err(ProofError::new(
            "atlas class-space basis contains a coboundary",
        ));
    };
    scale_row(&mut row, inverse_mod(coefficient, modulus), modulus);
    for existing in rows.values_mut() {
        if let Some(&factor) = existing.get(&pivot) {
            add_scaled_row(existing, &row, modulus - factor, modulus);
        }
    }
    rows.insert(pivot, row);
    Ok(())
}

pub(crate) fn is_coboundary(
    vertex_count: usize,
    edges: &[(usize, usize)],
    coefficients: &BTreeMap<(usize, usize), u64>,
    modulus: u64,
) -> bool {
    let adjacency = active_adjacency(vertex_count, edges);
    let potential = gauge_potential(&adjacency, coefficients, modulus);
    edges
        .iter()
        .all(|&(u, v)| (potential[u] + coefficient(coefficients, u, v)) % modulus == potential[v])
}

fn active_adjacency(vertex_count: usize, edges: &[(usize, usize)]) -> Vec<Vec<usize>> {
    let mut adjacency = vec![Vec::new(); vertex_count];
    for &(u, v) in edges {
        adjacency[u].push(v);
        adjacency[v].push(u);
    }
    for neighbors in &mut adjacency {
        neighbors.sort_unstable();
    }
    adjacency
}

fn gauge_potential(
    adjacency: &[Vec<usize>],
    coefficients: &BTreeMap<(usize, usize), u64>,
    modulus: u64,
) -> Vec<u64> {
    let mut potential = vec![None; adjacency.len()];
    let mut queue = VecDeque::new();
    for root in 0..adjacency.len() {
        if potential[root].is_some() {
            continue;
        }
        potential[root] = Some(0);
        queue.push_back(root);
        while let Some(u) = queue.pop_front() {
            let base = potential[u].expect("queued vertex has a potential");
            for &v in &adjacency[u] {
                if potential[v].is_none() {
                    potential[v] =
                        Some((base + oriented_coefficient(coefficients, u, v, modulus)) % modulus);
                    queue.push_back(v);
                }
            }
        }
    }
    potential.into_iter().map(Option::unwrap).collect()
}

fn add_scaled_row(target: &mut Sparse, source: &Sparse, factor: u64, modulus: u64) {
    if factor == 0 {
        return;
    }
    for (&index, &value) in source {
        let next = (target.get(&index).copied().unwrap_or(0) + factor * value) % modulus;
        if next == 0 {
            target.remove(&index);
        } else {
            target.insert(index, next);
        }
    }
}

fn scale_row(row: &mut Sparse, factor: u64, modulus: u64) {
    for value in row.values_mut() {
        *value = *value * factor % modulus;
    }
}

fn coefficient(coefficients: &BTreeMap<(usize, usize), u64>, u: usize, v: usize) -> u64 {
    coefficients.get(&(u, v)).copied().unwrap_or(0)
}

fn oriented_coefficient(
    coefficients: &BTreeMap<(usize, usize), u64>,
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
