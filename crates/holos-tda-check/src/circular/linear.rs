use std::collections::{BTreeMap, BTreeSet, VecDeque};

use crate::ProofError;
use crate::cohomology::Edge;

pub(super) fn adjacency(vertex_count: usize, edges: &[Edge]) -> Vec<BTreeSet<usize>> {
    let mut adjacency = vec![BTreeSet::new(); vertex_count];
    for edge in edges {
        adjacency[edge.u].insert(edge.v);
        adjacency[edge.v].insert(edge.u);
    }
    adjacency
}

pub(super) fn check_field_triangle_closure(
    vertex_count: usize,
    edges: &[Edge],
    terms: &[(Edge, u32)],
    modulus: u32,
) -> Result<(), ProofError> {
    if modulus < 2 {
        return Err(ProofError::new("circular field modulus is invalid"));
    }
    let coefficients = terms.iter().copied().collect::<BTreeMap<_, _>>();
    let adjacency = adjacency(vertex_count, edges);
    for u in 0..vertex_count {
        for &v in adjacency[u].range((std::ops::Bound::Excluded(u), std::ops::Bound::Unbounded)) {
            for &w in adjacency[v].range((std::ops::Bound::Excluded(v), std::ops::Bound::Unbounded))
            {
                if adjacency[u].contains(&w) {
                    let boundary = (u64::from(field_coefficient(&coefficients, u, v, modulus)?)
                        + u64::from(field_coefficient(&coefficients, v, w, modulus)?)
                        + u64::from(modulus)
                        - u64::from(field_coefficient(&coefficients, u, w, modulus)?))
                        % u64::from(modulus);
                    if boundary != 0 {
                        return Err(ProofError::new(
                            "circular source is not closed on an active triangle",
                        ));
                    }
                }
            }
        }
    }
    Ok(())
}

pub(crate) fn check_integer_triangle_closure(
    vertex_count: usize,
    edges: &[Edge],
    coefficients: &BTreeMap<Edge, i64>,
) -> Result<(), ProofError> {
    let adjacency = adjacency(vertex_count, edges);
    for u in 0..vertex_count {
        for &v in adjacency[u].range((std::ops::Bound::Excluded(u), std::ops::Bound::Unbounded)) {
            for &w in adjacency[v].range((std::ops::Bound::Excluded(v), std::ops::Bound::Unbounded))
            {
                if adjacency[u].contains(&w)
                    && integer_triangle_boundary(coefficients, u, v, w)? != 0
                {
                    return Err(ProofError::new(
                        "circular integer lift is not closed on an active triangle",
                    ));
                }
            }
        }
    }
    Ok(())
}

fn field_coefficient(
    coefficients: &BTreeMap<Edge, u32>,
    u: usize,
    v: usize,
    modulus: u32,
) -> Result<u32, ProofError> {
    let value = coefficients
        .get(&Edge {
            u: u.min(v),
            v: u.max(v),
        })
        .copied()
        .unwrap_or(0);
    if value >= modulus {
        return Err(ProofError::new(
            "circular field coefficient is outside its modulus",
        ));
    }
    if u < v {
        Ok(value)
    } else if value == 0 {
        Ok(0)
    } else {
        Ok(modulus - value)
    }
}

fn integer_coefficient(
    coefficients: &BTreeMap<Edge, i64>,
    u: usize,
    v: usize,
) -> Result<i64, ProofError> {
    if u < v {
        Ok(coefficients.get(&Edge { u, v }).copied().unwrap_or(0))
    } else {
        coefficients
            .get(&Edge { u: v, v: u })
            .copied()
            .unwrap_or(0)
            .checked_neg()
            .ok_or_else(|| ProofError::new("circular integer coefficient cannot be reversed"))
    }
}

fn integer_triangle_boundary(
    coefficients: &BTreeMap<Edge, i64>,
    u: usize,
    v: usize,
    w: usize,
) -> Result<i64, ProofError> {
    let uv = integer_coefficient(coefficients, u, v)?;
    let vw = integer_coefficient(coefficients, v, w)?;
    let uw = integer_coefficient(coefficients, u, w)?;
    uv.checked_add(vw)
        .and_then(|boundary| boundary.checked_sub(uw))
        .ok_or_else(|| ProofError::new("circular integer triangle boundary overflows"))
}

pub(crate) fn check_reduction(
    edges: &[Edge],
    source: &[(Edge, u32)],
    integral: &BTreeMap<Edge, i64>,
    multiplier: u32,
    modulus: u32,
) -> Result<(), ProofError> {
    let source = source.iter().copied().collect::<BTreeMap<_, _>>();
    if modulus < 2 {
        return Err(ProofError::new("circular field modulus is invalid"));
    }
    let modulus64 = i64::from(modulus);
    let modulus_u64 = u64::from(modulus);
    for &edge in edges {
        let actual = integral
            .get(&edge)
            .copied()
            .unwrap_or(0)
            .rem_euclid(modulus64);
        let expected = (u64::from(source.get(&edge).copied().unwrap_or(0)) * u64::from(multiplier))
            % modulus_u64;
        if actual as u64 != expected {
            return Err(ProofError::new(
                "circular integer lift has the wrong field reduction",
            ));
        }
    }
    Ok(())
}

pub(super) fn integral_divisibility(
    vertex_count: usize,
    edges: &[Edge],
    coefficients: &BTreeMap<Edge, i64>,
) -> Result<(u64, Vec<usize>), ProofError> {
    let (potential, roots) = integral_potentials(vertex_count, edges, coefficients)?;
    let divisor = integral_period_divisor(edges, coefficients, &potential)?;
    if divisor == 0 {
        Err(ProofError::new(
            "circular integer cocycle is the zero integer class",
        ))
    } else {
        Ok((divisor, roots))
    }
}

fn integral_potentials(
    vertex_count: usize,
    edges: &[Edge],
    coefficients: &BTreeMap<Edge, i64>,
) -> Result<(Vec<i64>, Vec<usize>), ProofError> {
    let adjacency = adjacency(vertex_count, edges);
    let mut potential = vec![0i64; vertex_count];
    // The integer potential and the harmonic gauge use the same least vertex.
    let mut roots = vec![vertex_count; vertex_count];
    let mut queue = VecDeque::new();
    for root in 0..vertex_count {
        if roots[root] != vertex_count {
            continue;
        }
        roots[root] = root;
        queue.push_back(root);
        while let Some(u) = queue.pop_front() {
            for &v in &adjacency[u] {
                if roots[v] == vertex_count {
                    roots[v] = root;
                    let coefficient = integer_coefficient(coefficients, u, v)?;
                    potential[v] = potential[u]
                        .checked_sub(coefficient)
                        .ok_or_else(|| ProofError::new("circular integer potential overflows"))?;
                    queue.push_back(v);
                }
            }
        }
    }
    Ok((potential, roots))
}

fn integral_period_divisor(
    edges: &[Edge],
    coefficients: &BTreeMap<Edge, i64>,
    potential: &[i64],
) -> Result<u64, ProofError> {
    let mut divisor = 0u64;
    for edge in edges {
        let coefficient = integer_coefficient(coefficients, edge.u, edge.v)?;
        let adjusted = coefficient
            .checked_add(potential[edge.v])
            .and_then(|value| value.checked_sub(potential[edge.u]))
            .ok_or_else(|| ProofError::new("circular integer period overflows"))?;
        divisor = gcd(divisor, adjusted.unsigned_abs());
    }
    Ok(divisor)
}

pub(crate) struct CheckedPotential {
    pub(crate) relative_residual: f64,
    pub(crate) roots: Vec<usize>,
}

pub(crate) fn verify_harmonic_claim(
    kind: &str,
    edges: &[Edge],
    coefficients: &BTreeMap<Edge, i64>,
    divisibility: u64,
    potential: &[f64],
    tolerance: f64,
) -> Result<CheckedPotential, ProofError> {
    let (actual, roots) = integral_divisibility(potential.len(), edges, coefficients)?;
    if actual != divisibility {
        return Err(ProofError::new(format!(
            "{kind} integral divisibility is wrong"
        )));
    }
    let origins = (0..roots.len()).filter(|&vertex| roots[vertex] == vertex);
    if origins.clone().any(|root| potential[root].to_bits() != 0) {
        return Err(ProofError::new(format!(
            "{kind} potential does not use the canonical component gauge"
        )));
    }
    let relative_residual = relative_residual(edges, coefficients, potential, origins)?;
    if relative_residual > tolerance {
        return Err(ProofError::new(format!(
            "{kind} relative residual {relative_residual} exceeds {tolerance}"
        )));
    }
    Ok(CheckedPotential {
        relative_residual,
        roots,
    })
}

fn relative_residual(
    edges: &[Edge],
    coefficients: &BTreeMap<Edge, i64>,
    potential: &[f64],
    roots: impl Iterator<Item = usize>,
) -> Result<f64, ProofError> {
    let mut right = vec![0.0; potential.len()];
    let mut residual = vec![0.0; potential.len()];
    let mut energy = 0.0;
    for edge in edges {
        let integral = integer_coefficient(coefficients, edge.u, edge.v)? as f64;
        right[edge.u] += integral;
        right[edge.v] -= integral;
        let harmonic = integral + potential[edge.v] - potential[edge.u];
        energy += harmonic * harmonic;
        residual[edge.u] -= harmonic;
        residual[edge.v] += harmonic;
    }
    for root in roots {
        right[root] = 0.0;
        residual[root] = 0.0;
    }
    let scale = max_abs(&right).max(1.0);
    let relative = max_abs(&residual) / scale;
    if !energy.is_finite() || !relative.is_finite() {
        Err(ProofError::new("circular harmonic claim is not finite"))
    } else {
        Ok(relative)
    }
}

fn max_abs(values: &[f64]) -> f64 {
    values.iter().map(|value| value.abs()).fold(0.0, f64::max)
}

fn gcd(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let remainder = a % b;
        a = b;
        b = remainder;
    }
    a
}
