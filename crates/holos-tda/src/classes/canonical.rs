use std::collections::{BTreeMap, VecDeque};

use rustc_hash::FxHashMap;
use sha2::{Digest, Sha256};

use crate::combinadic::BinomialTable;
use crate::linear::{SparseVector, inverse_mod, rref};
use crate::reduce::{RawH1Class, RawH1Term};
use crate::{Bar, Error, Result, SparseDistanceMatrix};

use super::model::{
    BasisClassId, Cocycle, CocycleTerm, CriticalPair, CriticalSimplex, IntervalGroupId,
    PersistentClass, PersistentClassProvenance, PersistentClassSpace,
};
use super::provenance::{active_graph_digest, source_graph_digest};
use super::validation::{
    adjacency, check_triangle_closure, checked_cocycle_terms, coefficient, oriented_coefficient,
    reject_coboundary,
};

pub(super) fn canonical_edge(u: usize, v: usize) -> (usize, usize) {
    if u < v { (u, v) } else { (v, u) }
}

pub(super) fn canonical_spaces(
    matrix: &SparseDistanceMatrix,
    modulus: u32,
    mut raw: Vec<RawH1Class>,
) -> Result<Vec<PersistentClassSpace>> {
    let n = matrix.len();
    let table = BinomialTable::new(n, 3, modulus)?;
    let levels = interval_groups(&mut raw);
    let Some((&largest, _)) = levels.last_key_value() else {
        return Ok(Vec::new());
    };
    let mut active: Vec<_> = matrix
        .edges()
        .filter(|&(_, _, value)| value <= f64::from_bits(largest))
        .collect();
    let mut spaces = Vec::new();
    for (bits, groups) in levels.into_iter().rev() {
        let scale = f64::from_bits(bits);
        // Decreasing scales remove edges without changing their endpoint order.
        if bits != largest {
            active.retain(|&(_, _, value)| value <= scale);
        }
        let endpoints = || active.iter().map(|&(u, v, _)| (u, v));
        let adjacency = adjacency(n, endpoints());
        let forest = spanning_forest(&adjacency);
        let digest = active_graph_digest(n, scale, || active.iter().copied());
        for group in groups {
            let interval = group[0].bar;
            let mut seeds = Vec::with_capacity(group.len());
            for class in group {
                let (cocycle, critical) = decode_seed(&table, n, modulus, scale, class)?;
                let row = checked_row(matrix, &cocycle, &active, &adjacency, &forest)?;
                seeds.push((critical, row));
            }
            seeds.sort_by(|a, b| critical_pair_order(&a.0, &b.0));
            let (critical_pairs, rows) = seeds.into_iter().unzip();
            let cocycles = basis_from_rows(rows, modulus, scale, |edge| {
                let (u, v, _) = active[edge];
                (u, v)
            })?;
            let (id, basis) = persistent_basis(interval, modulus, cocycles, digest);
            spaces.push(PersistentClassSpace {
                id,
                interval,
                basis,
                critical_pairs,
            });
        }
    }
    spaces.sort_unstable_by(|a, b| interval_order(a.interval, b.interval));
    Ok(spaces)
}

fn checked_row(
    matrix: &SparseDistanceMatrix,
    cocycle: &Cocycle,
    active: &[(usize, usize, f64)],
    adjacency: &[Vec<usize>],
    forest: &[(usize, usize)],
) -> Result<SparseVector> {
    let field = u64::from(cocycle.modulus);
    let coefficients = checked_cocycle_terms(matrix, cocycle)?;
    check_triangle_closure(adjacency, active.len(), &coefficients, field)?;
    let endpoints = active.iter().map(|&(u, v, _)| (u, v));
    let row = gauge_fixed_row(matrix.len(), endpoints, forest, &coefficients, field);
    // The forest fixes the potential up to one constant per component.
    reject_coboundary(row.is_zero())?;
    Ok(row)
}

fn interval_order(a: Bar, b: Bar) -> std::cmp::Ordering {
    a.birth
        .total_cmp(&b.birth)
        .then(a.death.total_cmp(&b.death))
}

fn interval_groups(raw: &mut [RawH1Class]) -> BTreeMap<u64, Vec<&mut [RawH1Class]>> {
    for class in &mut *raw {
        // Scalar thresholds accept either zero. Class identifiers hash the scale bits.
        if class.scale == 0.0 {
            class.scale = 0.0;
        }
    }
    raw.sort_by(|a, b| interval_order(a.bar, b.bar));
    let mut levels = BTreeMap::<_, Vec<_>>::new();
    // Group intervals first so a scale mismatch cannot split one basis.
    for group in raw.chunk_by_mut(|a, b| bar_bits_equal(a.bar, b.bar)) {
        levels
            .entry(group[0].scale.to_bits())
            .or_default()
            .push(group);
    }
    levels
}

fn decode_seed(
    table: &BinomialTable,
    n: usize,
    modulus: u32,
    scale: f64,
    class: &mut RawH1Class,
) -> Result<(Cocycle, CriticalPair)> {
    let raw = std::mem::take(&mut class.terms);
    let cocycle = Cocycle {
        modulus,
        scale: class.scale,
        terms: canonical_terms(table, n, modulus, class.scale, &raw)?,
    };
    check_field_and_scale(&cocycle, modulus, scale)?;
    let critical = CriticalPair {
        birth: decode_critical(table, n, 1, class.birth),
        death: class.death.map(|death| decode_critical(table, n, 2, death)),
    };
    Ok((cocycle, critical))
}

fn decode_critical(
    table: &BinomialTable,
    n: usize,
    dim: usize,
    simplex: crate::simplex::Simplex,
) -> CriticalSimplex {
    let mut vertices = Vec::new();
    table.unrank(simplex.index, dim, n, &mut vertices);
    CriticalSimplex {
        vertices,
        value: simplex.diameter,
    }
}

fn critical_pair_order(a: &CriticalPair, b: &CriticalPair) -> std::cmp::Ordering {
    a.birth
        .vertices
        .cmp(&b.birth.vertices)
        .then_with(|| match (&a.death, &b.death) {
            (Some(a), Some(b)) => a.vertices.cmp(&b.vertices),
            (None, Some(_)) => std::cmp::Ordering::Greater,
            (Some(_), None) => std::cmp::Ordering::Less,
            (None, None) => std::cmp::Ordering::Equal,
        })
}

pub(super) fn bar_bits_equal(a: Bar, b: Bar) -> bool {
    a.dim == b.dim
        && a.birth.to_bits() == b.birth.to_bits()
        && a.death.to_bits() == b.death.to_bits()
}

fn canonical_terms(
    table: &BinomialTable,
    n: usize,
    modulus: u32,
    scale: f64,
    raw: &[RawH1Term],
) -> Result<Vec<CocycleTerm>> {
    let modulus64 = modulus as u64;
    let mut by_edge: FxHashMap<(usize, usize), u64> = FxHashMap::default();
    for term in raw.iter().filter(|term| term.simplex.diameter <= scale) {
        let edge = table.unrank_edge(term.simplex.index, n);
        let slot = by_edge.entry(edge).or_insert(0);
        *slot = (*slot + term.coefficient) % modulus64;
    }
    normalize_map(by_edge, modulus64)
}

pub(super) fn normalize_map(
    by_edge: FxHashMap<(usize, usize), u64>,
    modulus: u64,
) -> Result<Vec<CocycleTerm>> {
    let mut terms: Vec<CocycleTerm> = by_edge
        .into_iter()
        .filter_map(|((u, v), coefficient)| {
            let coefficient = coefficient % modulus;
            (coefficient != 0).then_some(CocycleTerm {
                u,
                v,
                coefficient: coefficient as u32,
            })
        })
        .collect();
    terms.sort_unstable();
    let Some(first) = terms.first() else {
        return Err(Error::InvalidInput(
            "H1 reduction produced an empty representative".into(),
        ));
    };
    let inverse = inverse_mod(first.coefficient as u64, modulus);
    for term in &mut terms {
        term.coefficient = ((term.coefficient as u64 * inverse) % modulus) as u32;
    }
    Ok(terms)
}

pub(super) fn canonical_space_basis<'a, C>(
    matrix: &SparseDistanceMatrix,
    modulus: u32,
    cocycles: C,
) -> Result<Vec<Cocycle>>
where
    C: IntoIterator<Item = &'a Cocycle>,
    C::IntoIter: Clone,
{
    let cocycles = cocycles.into_iter();
    let Some(first) = cocycles.clone().next() else {
        return Ok(Vec::new());
    };
    for cocycle in cocycles.clone() {
        check_field_and_scale(cocycle, modulus, first.scale)?;
    }
    let active_edges: Vec<_> = matrix
        .edges()
        .filter(|&(_, _, value)| value <= first.scale)
        .map(|(u, v, _)| (u, v))
        .collect();
    let rows = gauge_fixed_rows(matrix.len(), &active_edges, cocycles, u64::from(modulus));
    basis_from_rows(rows, modulus, first.scale, |edge| active_edges[edge])
}

fn check_field_and_scale(cocycle: &Cocycle, modulus: u32, scale: f64) -> Result<()> {
    if cocycle.modulus != modulus || cocycle.scale.to_bits() != scale.to_bits() {
        return Err(Error::InvalidInput(
            "class-space cocycles do not share a field and scale".into(),
        ));
    }
    Ok(())
}

fn basis_from_rows(
    rows: Vec<SparseVector>,
    modulus: u32,
    scale: f64,
    endpoints: impl Fn(usize) -> (usize, usize),
) -> Result<Vec<Cocycle>> {
    let count = rows.len();
    let basis = rref(rows, u64::from(modulus));
    if basis.len() != count {
        return Err(Error::InvalidInput(
            "class-space basis contains a coboundary".into(),
        ));
    }
    Ok(basis
        .into_iter()
        .map(|row| Cocycle {
            modulus,
            scale,
            terms: row
                .0
                .into_iter()
                .map(|(edge, coefficient)| {
                    let (u, v) = endpoints(edge);
                    CocycleTerm { u, v, coefficient }
                })
                .collect(),
        })
        .collect())
}

/// Restrict the cocycles to the ordered edges and set tree coefficients to zero.
pub(crate) fn gauge_fixed_rows<'a>(
    vertex_count: usize,
    edges: &[(usize, usize)],
    cocycles: impl Iterator<Item = &'a Cocycle>,
    modulus: u64,
) -> Vec<SparseVector> {
    let forest = spanning_forest(&adjacency(vertex_count, edges.iter().copied()));
    cocycles
        .map(|cocycle| {
            let coefficients = cocycle
                .terms
                .iter()
                .map(|term| ((term.u, term.v), term.coefficient as u64))
                .collect();
            gauge_fixed_row(
                vertex_count,
                edges.iter().copied(),
                &forest,
                &coefficients,
                modulus,
            )
        })
        .collect()
}

fn gauge_fixed_row(
    vertex_count: usize,
    active_edges: impl Iterator<Item = (usize, usize)>,
    forest: &[(usize, usize)],
    coefficients: &FxHashMap<(usize, usize), u64>,
    modulus: u64,
) -> SparseVector {
    let mut potential = vec![0; vertex_count];
    for &(u, v) in forest {
        potential[v] = (potential[u] + oriented_coefficient(coefficients, u, v, modulus)) % modulus;
    }
    let mut row = SparseVector::default();
    for (index, (u, v)) in active_edges.enumerate() {
        let original = coefficient(coefficients, u, v);
        let adjusted = (original + potential[u] + modulus - potential[v]) % modulus;
        row.insert(index, adjusted as u32);
    }
    row
}

fn spanning_forest(adjacency: &[Vec<usize>]) -> Vec<(usize, usize)> {
    let vertex_count = adjacency.len();
    let mut seen = vec![false; vertex_count];
    let mut forest = Vec::new();
    let mut queue = VecDeque::new();
    for root in 0..vertex_count {
        if seen[root] {
            continue;
        }
        seen[root] = true;
        queue.push_back(root);
        while let Some(u) = queue.pop_front() {
            for &v in &adjacency[u] {
                if !seen[v] {
                    seen[v] = true;
                    forest.push((u, v));
                    queue.push_back(v);
                }
            }
        }
    }
    forest
}

pub(super) fn recanonicalize_space(
    matrix: &SparseDistanceMatrix,
    space: &mut PersistentClassSpace,
) -> Result<()> {
    let first = space
        .basis
        .first()
        .ok_or_else(|| Error::InvalidInput("class space has no basis".into()))?;
    let modulus = first.cocycle.modulus;
    let cocycles = canonical_space_basis(
        matrix,
        modulus,
        space.basis.iter().map(|class| &class.cocycle),
    )?;
    let graph_digest = source_graph_digest(matrix, first.cocycle.scale);
    (space.id, space.basis) = persistent_basis(space.interval, modulus, cocycles, graph_digest);
    Ok(())
}

fn persistent_basis(
    interval: Bar,
    modulus: u32,
    cocycles: Vec<Cocycle>,
    graph_digest: [u8; 32],
) -> (IntervalGroupId, Vec<PersistentClass>) {
    let id = group_id(interval, modulus, cocycles.iter());
    let basis = cocycles
        .into_iter()
        .enumerate()
        .map(|(basis_index, cocycle)| {
            let class_id = basis_class_id(id, basis_index, &cocycle);
            let provenance = PersistentClassProvenance::from_parts(
                graph_digest,
                *class_id.as_bytes(),
                interval,
                cocycle.modulus,
                cocycle.scale,
            );
            PersistentClass {
                id: class_id,
                group_id: id,
                basis_index,
                interval,
                cocycle,
                provenance: Some(provenance),
            }
        })
        .collect();
    (id, basis)
}

pub(super) fn group_id<'a>(
    interval: Bar,
    modulus: u32,
    basis: impl ExactSizeIterator<Item = &'a Cocycle>,
) -> IntervalGroupId {
    let mut hash = Sha256::new();
    hash.update(b"holos-h1-class-space-v1");
    hash.update((interval.dim as u64).to_be_bytes());
    hash.update(interval.birth.to_bits().to_be_bytes());
    hash.update(interval.death.to_bits().to_be_bytes());
    hash.update(modulus.to_be_bytes());
    hash.update((basis.len() as u64).to_be_bytes());
    for cocycle in basis {
        hash.update(cocycle.scale.to_bits().to_be_bytes());
        hash.update((cocycle.terms.len() as u64).to_be_bytes());
        for term in &cocycle.terms {
            hash.update((term.u as u64).to_be_bytes());
            hash.update((term.v as u64).to_be_bytes());
            hash.update(term.coefficient.to_be_bytes());
        }
    }
    IntervalGroupId::from_bytes(hash.finalize().into())
}

pub(super) fn basis_class_id(
    group: IntervalGroupId,
    basis_index: usize,
    cocycle: &Cocycle,
) -> BasisClassId {
    let mut hash = Sha256::new();
    hash.update(b"holos-h1-basis-class-v1");
    hash.update(group.as_bytes());
    hash.update((basis_index as u64).to_be_bytes());
    hash.update(cocycle.scale.to_bits().to_be_bytes());
    for term in &cocycle.terms {
        hash.update((term.u as u64).to_be_bytes());
        hash.update((term.v as u64).to_be_bytes());
        hash.update(term.coefficient.to_be_bytes());
    }
    BasisClassId::from_bytes(hash.finalize().into())
}
