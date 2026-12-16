use std::collections::BTreeMap;

use crate::classes::Cocycle;
use crate::{Error, Result, SparseDistanceMatrix};

use super::harmonic::check_integer_triangle_closure;
use super::model::IntegralCocycleTerm;

const INTEGRAL_COEFFICIENT_LIMIT: i64 = 1i64 << 31;

/// Find the first closed centered lift of a checked odd-prime cocycle.
pub(super) fn centered_integral_lift(cocycle: &Cocycle) -> Result<(u32, Vec<IntegralCocycleTerm>)> {
    let modulus = u64::from(cocycle.modulus);
    let mut support = BTreeMap::<usize, Vec<(usize, u32)>>::new();
    for term in &cocycle.terms {
        support
            .entry(term.u)
            .or_default()
            .push((term.v, term.coefficient));
    }
    // In a closed cocycle a triangle has zero, two, or three supported edges.
    // Centering at an odd prime preserves cancellation on the two-edge case.
    // Opposite multipliers give opposite lifts, so the smaller one wins.
    for multiplier in 1..=modulus / 2 {
        if supported_triangles_close(&support, multiplier, modulus) {
            let terms = cocycle
                .terms
                .iter()
                .map(|term| IntegralCocycleTerm {
                    u: term.u,
                    v: term.v,
                    coefficient: centered_coefficient(term.coefficient, multiplier, modulus),
                })
                .collect();
            return Ok((multiplier as u32, terms));
        }
    }
    Err(Error::InvalidInput(
        "no centered scalar integral lift is closed; supply a checked integral lift".into(),
    ))
}

fn centered_coefficient(coefficient: u32, multiplier: u64, modulus: u64) -> i64 {
    let residue = u64::from(coefficient) * multiplier % modulus;
    if residue > modulus / 2 {
        residue as i64 - modulus as i64
    } else {
        residue as i64
    }
}

fn supported_triangles_close(
    support: &BTreeMap<usize, Vec<(usize, u32)>>,
    multiplier: u64,
    modulus: u64,
) -> bool {
    let center = |value| centered_coefficient(value, multiplier, modulus);
    support.values().all(|neighbors| {
        neighbors.iter().enumerate().all(|(index, &(v, uv))| {
            support.get(&v).is_none_or(|other| {
                let uv = center(uv);
                crate::distances::intersect_by_key(&neighbors[index + 1..], other, |&(w, _)| w)
                    .all(|(&(_, uw), &(_, vw))| uv + center(vw) == center(uw))
            })
        })
    })
}

pub(super) struct CheckedLift {
    pub(super) active: Vec<(usize, usize)>,
    pub(super) coefficients: BTreeMap<(usize, usize), i64>,
}

pub(super) fn check_integral_lift(
    graph: &SparseDistanceMatrix,
    cocycle: &Cocycle,
    field_multiplier: u32,
    terms: &[IntegralCocycleTerm],
) -> Result<CheckedLift> {
    if field_multiplier == 0 || field_multiplier >= cocycle.modulus {
        return Err(Error::InvalidInput(
            "circular field multiplier must be nonzero and below the modulus".into(),
        ));
    }
    if terms.is_empty()
        || terms
            .windows(2)
            .any(|pair| (pair[0].u, pair[0].v) >= (pair[1].u, pair[1].v))
    {
        return Err(Error::InvalidInput(
            "integral cocycle terms are empty or not canonical".into(),
        ));
    }
    if terms.iter().any(|term| {
        term.u >= term.v
            || term.v >= graph.len()
            || term.coefficient == 0
            || term.coefficient.unsigned_abs() > INTEGRAL_COEFFICIENT_LIMIT as u64
            || graph.get(term.u, term.v) > cocycle.scale
    }) {
        return Err(Error::InvalidInput(
            "integral cocycle has an invalid active-edge term".into(),
        ));
    }
    let active = active_edges(graph, cocycle.scale);
    let coefficients = terms
        .iter()
        .map(|term| ((term.u, term.v), term.coefficient))
        .collect::<BTreeMap<_, _>>();
    check_integer_triangle_closure(graph.len(), &active, &coefficients)?;
    let modulus = i64::from(cocycle.modulus);
    let actual = terms.iter().filter_map(|term| {
        let value = term.coefficient.rem_euclid(modulus);
        (value != 0).then_some((term.u, term.v, value))
    });
    let expected = cocycle.terms.iter().map(|term| {
        let value = i64::from(term.coefficient) * i64::from(field_multiplier) % modulus;
        (term.u, term.v, value)
    });
    if actual.ne(expected) {
        return Err(Error::InvalidInput(
            "integral cocycle does not reduce to the multiplied field cocycle".into(),
        ));
    }
    Ok(CheckedLift {
        active,
        coefficients,
    })
}

pub(super) fn infer_field_multiplier(
    cocycle: &Cocycle,
    terms: &[IntegralCocycleTerm],
) -> Result<u32> {
    let first = cocycle
        .terms
        .first()
        .expect("a validated cocycle has a term");
    let integral = terms
        .iter()
        .find(|term| (term.u, term.v) == (first.u, first.v))
        .map(|term| term.coefficient)
        .unwrap_or(0);
    let modulus = i64::from(cocycle.modulus);
    let residue = integral.rem_euclid(modulus) as u64;
    if residue == 0 {
        return Err(Error::InvalidInput(
            "integral cocycle has no nonzero field multiplier".into(),
        ));
    }
    Ok(
        (residue * inverse_mod(u64::from(first.coefficient), u64::from(cocycle.modulus))
            % u64::from(cocycle.modulus)) as u32,
    )
}

pub(crate) fn active_edges(graph: &SparseDistanceMatrix, scale: f64) -> Vec<(usize, usize)> {
    graph
        .edges()
        .filter(|&(_, _, value)| value <= scale)
        .map(|(u, v, _)| (u, v))
        .collect()
}

pub(super) fn inverse_mod(value: u64, modulus: u64) -> u64 {
    let mut result = 1u64;
    let mut base = value;
    let mut exponent = modulus - 2;
    while exponent > 0 {
        if exponent & 1 == 1 {
            result = result * base % modulus;
        }
        base = base * base % modulus;
        exponent >>= 1;
    }
    result
}
