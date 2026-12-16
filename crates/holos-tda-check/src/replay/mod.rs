//! Independent H1 cohomology replay over a filtered graph.
//!
//! Persistent class checking uses the replay directly.

mod basis;
mod complex;
mod identity;

use std::collections::BTreeMap;

use crate::proof::Graph;
use crate::{ProofBar, ProofError, ProofLimits, inverse_mod, is_prime};

pub(crate) use basis::is_coboundary;
pub(crate) use complex::Complex;
pub(crate) use identity::{basis_class_id, group_id};

type Sparse = BTreeMap<usize, u64>;
type Entries = Vec<(usize, u64)>;

/// Collection bounds for one H1 replay.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct ReplayLimits {
    pub(crate) max_vertices: usize,
    pub(crate) max_edges: usize,
    pub(crate) max_triangles: usize,
    /// Bounds stored change-of-basis terms, incidence entries, and the
    /// combined working row and change column.
    pub(crate) max_terms: usize,
    pub(crate) max_critical_pairs: usize,
    pub(crate) max_cocycle_terms: usize,
    pub(crate) max_spaces: usize,
    pub(crate) max_basis: usize,
}

impl From<ProofLimits> for ReplayLimits {
    fn from(limits: ProofLimits) -> Self {
        Self {
            max_vertices: limits.max_vertices,
            max_edges: limits.max_edges,
            max_triangles: limits.max_triangles,
            max_terms: limits.max_terms,
            max_critical_pairs: limits.max_bars,
            max_cocycle_terms: limits.max_terms,
            max_spaces: limits.max_bars,
            max_basis: limits.max_bars,
        }
    }
}

/// One normalized finite-field coefficient on an active edge.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) struct CocycleTerm {
    pub(crate) u: usize,
    pub(crate) v: usize,
    pub(crate) coefficient: u32,
}

/// One pair-linked cohomology seed before equal-interval row reduction.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct RawPairSeed {
    pub(crate) pair: ReplayPair,
    pub(crate) scale: f64,
    /// The normalized edge cocycle obtained from this seed at `scale`.
    pub(crate) terms: Vec<CocycleTerm>,
}

/// One H1 interval and its checked creator and destroyer simplices.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct ReplayPair {
    pub(crate) interval: ProofBar,
    pub(crate) birth: [usize; 2],
    pub(crate) death: Option<[usize; 3]>,
}

/// One deterministic canonical basis for an equal-interval group.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct ReplayGroup {
    pub(crate) interval: ProofBar,
    pub(crate) scale: f64,
    pub(crate) pairs: Vec<ReplayPair>,
    pub(crate) basis: Vec<Vec<CocycleTerm>>,
    pub(crate) id: [u8; 32],
    pub(crate) class_ids: Vec<[u8; 32]>,
}

/// Complete reverse-cohomology replay output for one filtered graph.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct ReplayResult {
    pub(crate) seeds: Vec<RawPairSeed>,
    pub(crate) groups: Vec<ReplayGroup>,
}

/// Replay the fixed scalar H1 class profile and construct canonical groups.
///
/// The replay uses all filtered edges and triangles. It first reproduces the
/// producer's dimension-zero cycle-edge order, then reduces the explicit
/// coboundary matrix in reverse edge order. Equal-interval seeds are passed to
/// the checker canonicalization code after their representative scale is
/// applied.
pub(crate) fn replay_h1(
    graph: &Graph,
    threshold: Option<f64>,
    modulus: u32,
    limits: ReplayLimits,
) -> Result<ReplayResult, ProofError> {
    check_modulus(modulus)?;
    check_threshold(threshold)?;
    if graph.vertex_count > limits.max_vertices {
        return Err(ProofError::new("replay vertex count exceeds the limit"));
    }
    // Each triangle contributes three entries to the edge-to-triangle incidence.
    let triangle_limit = limits.max_triangles.min(limits.max_terms / 3);
    let complex = Complex::build(graph, threshold, limits.max_edges, triangle_limit)?;
    let terminal = terminal_level(graph, threshold);
    // Release the reduction columns before building canonical bases.
    let (mut seeds, mut closure) = {
        let incidence = cochain_incidence(&complex, modulus, limits.max_terms)?;
        let mut replay = CohomologyReplay::new(&complex, modulus, terminal, limits);
        let cycles = cycle_edges(&complex);
        for (edge, entries) in incidence.into_iter().enumerate().rev() {
            if cycles[edge] {
                replay.reduce_edge(edge, entries)?;
            }
        }
        (replay.seeds, replay.closure)
    };
    seeds.sort_by(seed_order);
    let groups = replay_groups(&seeds, graph, &mut closure, modulus, limits)?;
    Ok(ReplayResult { seeds, groups })
}

struct CohomologyReplay<'a> {
    complex: &'a Complex,
    closure: CocycleCheck<'a>,
    modulus: u64,
    terminal: f64,
    limits: ReplayLimits,
    pivots: BTreeMap<usize, ReducedColumn>,
    seeds: Vec<RawPairSeed>,
    stored_terms: usize,
    cocycle_terms: usize,
}

struct ReducedColumn {
    row: Entries,
    transform: Entries,
    pivot_inverse: u64,
}

impl<'a> CohomologyReplay<'a> {
    fn new(complex: &'a Complex, modulus: u32, terminal: f64, limits: ReplayLimits) -> Self {
        Self {
            complex,
            closure: CocycleCheck::new(complex),
            modulus: modulus as u64,
            terminal,
            limits,
            pivots: BTreeMap::new(),
            seeds: Vec::new(),
            stored_terms: 0,
            cocycle_terms: 0,
        }
    }

    fn reduce_edge(&mut self, edge: usize, entries: Entries) -> Result<(), ProofError> {
        check_working_addition(entries.len(), 0, self.limits.max_terms)?;
        let (row, transform) = self.reduce_column(edge, entries)?;
        match row.first() {
            Some(&(pivot, _)) => self.finish_paired_edge(edge, pivot, row, transform),
            None => self.emit_essential(edge, &transform),
        }
    }

    fn reduce_column(
        &self,
        edge: usize,
        entries: Entries,
    ) -> Result<(Entries, Entries), ProofError> {
        // Incidence lists already follow triangle order. Only a pivot
        // collision needs mutable sparse columns.
        if entries
            .first()
            .is_none_or(|(pivot, _)| !self.pivots.contains_key(pivot))
        {
            return Ok((entries, vec![(edge, 1)]));
        }
        let mut row: Sparse = entries.into_iter().collect();
        let mut transform = Sparse::from([(edge, 1)]);
        while let Some((&pivot, &coefficient)) = row.first_key_value() {
            let Some(reducer) = self.pivots.get(&pivot) else {
                break;
            };
            let factor =
                (self.modulus - coefficient * reducer.pivot_inverse % self.modulus) % self.modulus;
            add_scaled(
                &mut row,
                &reducer.row,
                factor,
                self.modulus,
                transform.len(),
                self.limits.max_terms,
            )?;
            add_scaled(
                &mut transform,
                &reducer.transform,
                factor,
                self.modulus,
                row.len(),
                self.limits.max_terms,
            )?;
        }
        Ok((row.into_iter().collect(), transform.into_iter().collect()))
    }

    fn finish_paired_edge(
        &mut self,
        edge: usize,
        pivot: usize,
        row: Entries,
        transform: Entries,
    ) -> Result<(), ProofError> {
        let birth = self.complex.edges[edge];
        let death = self.complex.triangles[pivot];
        let pair = (death.value > birth.value).then(|| ReplayPair {
            interval: ProofBar {
                dimension: 1,
                birth: birth.value,
                death: death.value,
            },
            birth: birth.vertices,
            death: Some(death.vertices(&self.complex.edges)),
        });
        self.account_reducer(pivot, row.len(), transform.len())?;
        if let Some(pair) = pair {
            self.emit_seed(pair, previous_float(death.value), &transform)?;
        }
        let pivot_inverse = inverse_mod(row[0].1, self.modulus);
        self.pivots.insert(
            pivot,
            ReducedColumn {
                row,
                transform,
                pivot_inverse,
            },
        );
        Ok(())
    }

    fn emit_essential(
        &mut self,
        edge: usize,
        transform: &[(usize, u64)],
    ) -> Result<(), ProofError> {
        let birth = self.complex.edges[edge];
        let pair = ReplayPair {
            interval: ProofBar {
                dimension: 1,
                birth: birth.value,
                death: f64::INFINITY,
            },
            birth: birth.vertices,
            death: None,
        };
        let scale = self.terminal;
        self.emit_seed(pair, scale, transform)
    }

    fn account_reducer(
        &mut self,
        pivot: usize,
        row_terms: usize,
        transform_terms: usize,
    ) -> Result<(), ProofError> {
        if self.pivots.contains_key(&pivot) {
            return Err(ProofError::new(
                "replay produced a duplicate coboundary pivot",
            ));
        }
        let added = row_terms
            .checked_add(transform_terms)
            .ok_or_else(|| ProofError::new("replay term count overflows usize"))?;
        self.stored_terms = self
            .stored_terms
            .checked_add(added)
            .ok_or_else(|| ProofError::new("replay term count overflows usize"))?;
        if self.stored_terms > self.limits.max_terms {
            return Err(ProofError::new(
                "replay change-of-basis terms exceed the limit",
            ));
        }
        Ok(())
    }

    fn emit_seed(
        &mut self,
        pair: ReplayPair,
        scale: f64,
        transform: &[(usize, u64)],
    ) -> Result<(), ProofError> {
        if self.seeds.len() == self.limits.max_critical_pairs {
            return Err(ProofError::new(
                "replay critical-pair count exceeds the limit",
            ));
        }
        let terms = canonical_seed(self.complex, self.modulus, scale, transform)?;
        self.closure.check(scale, &terms, self.modulus)?;
        if terms.len() > self.limits.max_cocycle_terms {
            return Err(ProofError::new("replay cocycle exceeds the term limit"));
        }
        self.cocycle_terms = self
            .cocycle_terms
            .checked_add(terms.len())
            .ok_or_else(|| ProofError::new("replay cocycle term count overflows usize"))?;
        if self.cocycle_terms > self.limits.max_cocycle_terms {
            return Err(ProofError::new("replay cocycle terms exceed the limit"));
        }
        self.seeds.push(RawPairSeed { pair, scale, terms });
        Ok(())
    }
}

fn replay_groups(
    seeds: &[RawPairSeed],
    graph: &Graph,
    closure: &mut CocycleCheck<'_>,
    modulus: u32,
    limits: ReplayLimits,
) -> Result<Vec<ReplayGroup>, ProofError> {
    let mut groups = Vec::new();
    let mut basis_count = 0;
    let mut remaining_terms = limits.max_cocycle_terms;
    let mut start = 0;
    while start < seeds.len() {
        if groups.len() == limits.max_spaces {
            return Err(ProofError::new(
                "replay class-space count exceeds the limit",
            ));
        }
        let interval = seeds[start].pair.interval;
        let end = interval_end(seeds, start, interval);
        let group = replay_group(
            &seeds[start..end],
            graph,
            closure,
            modulus,
            limits.max_basis,
            &mut remaining_terms,
        )?;
        account_basis_count(&mut basis_count, group.basis.len(), limits.max_basis)?;
        groups.push(group);
        start = end;
    }
    Ok(groups)
}

fn account_basis_count(total: &mut usize, added: usize, limit: usize) -> Result<(), ProofError> {
    *total = total
        .checked_add(added)
        .ok_or_else(|| ProofError::new("replay basis count overflows usize"))?;
    if *total > limit {
        return Err(ProofError::new("replay basis count exceeds the limit"));
    }
    Ok(())
}

fn interval_end(seeds: &[RawPairSeed], start: usize, interval: ProofBar) -> usize {
    let mut end = start + 1;
    while end < seeds.len() && bar_bits_equal(seeds[end].pair.interval, interval) {
        end += 1;
    }
    end
}

fn replay_group(
    seeds: &[RawPairSeed],
    graph: &Graph,
    closure: &mut CocycleCheck<'_>,
    modulus: u32,
    max_basis: usize,
    remaining_terms: &mut usize,
) -> Result<ReplayGroup, ProofError> {
    if seeds.len() > max_basis {
        return Err(ProofError::new(
            "replay class-space basis exceeds the limit",
        ));
    }
    let interval = seeds[0].pair.interval;
    let scale = seeds[0].scale;
    check_group_scales(seeds, scale)?;
    let seed_terms = seeds.iter().map(|seed| seed.terms.as_slice());
    let basis = basis::canonical_basis(graph, modulus, scale, seed_terms, remaining_terms)?;
    if basis.len() != seeds.len() {
        return Err(ProofError::new(
            "replay class-space rank differs from interval multiplicity",
        ));
    }
    let id = group_id(interval, modulus, scale, &basis);
    let class_ids = basis
        .iter()
        .enumerate()
        .map(|(index, terms)| basis_class_id(id, index, scale, terms))
        .collect();
    for terms in &basis {
        closure.check(scale, terms, u64::from(modulus))?;
    }
    // Equal-interval seeds are already sorted by their critical pairs.
    let pairs = seeds.iter().map(|seed| seed.pair).collect();
    Ok(ReplayGroup {
        interval,
        scale,
        pairs,
        basis,
        id,
        class_ids,
    })
}

fn check_group_scales(seeds: &[RawPairSeed], scale: f64) -> Result<(), ProofError> {
    if seeds
        .iter()
        .any(|seed| seed.scale.to_bits() != scale.to_bits())
    {
        return Err(ProofError::new(
            "replay equal-interval seeds have different representative scales",
        ));
    }
    Ok(())
}

fn cycle_edges(complex: &Complex) -> Vec<bool> {
    let mut sets = DisjointSet::new(complex.vertex_count);
    complex
        .edges
        .iter()
        .map(|edge| !sets.union(edge.vertices[0], edge.vertices[1]))
        .collect()
}

fn cochain_incidence(
    complex: &Complex,
    modulus: u32,
    max_terms: usize,
) -> Result<Vec<Entries>, ProofError> {
    let total_terms = complex
        .triangles
        .len()
        .checked_mul(3)
        .ok_or_else(|| ProofError::new("replay incidence term count overflows usize"))?;
    if total_terms > max_terms {
        return Err(ProofError::new("replay incidence terms exceed the limit"));
    }
    let mut edge_degrees = vec![0usize; complex.edges.len()];
    for simplex in &complex.triangles {
        for edge in simplex.rows {
            edge_degrees[edge] += 1;
        }
    }
    let mut incidence: Vec<Entries> = edge_degrees.into_iter().map(Vec::with_capacity).collect();
    for (triangle, simplex) in complex.triangles.iter().enumerate() {
        let [uv, uw, vw] = simplex.rows;
        incidence[uv].push((triangle, 1));
        incidence[uw].push((triangle, u64::from(modulus) - 1));
        incidence[vw].push((triangle, 1));
    }
    Ok(incidence)
}

fn canonical_seed(
    complex: &Complex,
    modulus: u64,
    scale: f64,
    transform: &[(usize, u64)],
) -> Result<Vec<CocycleTerm>, ProofError> {
    let mut terms = Vec::new();
    for &(edge, coefficient) in transform {
        let Some(simplex) = complex.edges.get(edge) else {
            return Err(ProofError::new(
                "replay transform references an absent edge",
            ));
        };
        if simplex.value <= scale {
            let coefficient = (coefficient % modulus) as u32;
            if coefficient != 0 {
                let [u, v] = simplex.vertices;
                terms.push(CocycleTerm { u, v, coefficient });
            }
        }
    }
    // Each filtered edge has a unique endpoint pair.
    terms.sort_unstable_by_key(|term| (term.u, term.v));
    let Some(first) = terms.first() else {
        return Err(ProofError::new(
            "replay produced an empty H1 representative",
        ));
    };
    let inverse = inverse_mod(first.coefficient as u64, modulus);
    for term in &mut terms {
        term.coefficient = (term.coefficient as u64 * inverse % modulus) as u32;
    }
    Ok(terms)
}

struct CocycleCheck<'a> {
    complex: &'a Complex,
    coefficients: Vec<u32>,
    touched: Vec<usize>,
}

impl<'a> CocycleCheck<'a> {
    fn new(complex: &'a Complex) -> Self {
        Self {
            complex,
            coefficients: Vec::new(),
            touched: Vec::new(),
        }
    }

    fn check(&mut self, scale: f64, terms: &[CocycleTerm], modulus: u64) -> Result<(), ProofError> {
        let complex = self.complex;
        if complex.triangles.first().is_none_or(|t| t.value > scale) {
            return Ok(());
        }
        // Clear only the previous support, even for a sparse cochain on a large graph.
        let coefficients = &mut self.coefficients;
        coefficients.resize(complex.edges.len(), 0);
        for index in self.touched.drain(..) {
            coefficients[index] = 0;
        }
        for term in terms {
            let index = complex.edge_position((term.u, term.v)).ok_or_else(|| {
                ProofError::new("replay representative references an absent edge")
            })?;
            debug_assert!(u64::from(term.coefficient) < modulus);
            coefficients[index] = term.coefficient;
            self.touched.push(index);
        }
        for simplex in complex
            .triangles
            .iter()
            .take_while(|triangle| triangle.value <= scale)
        {
            let [uv, uw, vw] = simplex.rows;
            let sum = u64::from(coefficients[uv]) + u64::from(coefficients[vw]);
            if sum % modulus != u64::from(coefficients[uw]) {
                let [u, v, w] = simplex.vertices(&complex.edges);
                return Err(ProofError::new(format!(
                    "replay representative is not closed on triangle ({u}, {v}, {w})"
                )));
            }
        }
        Ok(())
    }
}

fn check_working_addition(
    terms: usize,
    other_terms: usize,
    limit: usize,
) -> Result<(), ProofError> {
    let total = terms
        .checked_add(other_terms)
        .and_then(|length| length.checked_add(1))
        .ok_or_else(|| ProofError::new("replay working term count overflows usize"))?;
    if total > limit {
        return Err(ProofError::new(
            "replay working column exceeds the term limit",
        ));
    }
    Ok(())
}

fn add_scaled(
    target: &mut Sparse,
    source: &[(usize, u64)],
    factor: u64,
    modulus: u64,
    other_len: usize,
    limit: usize,
) -> Result<(), ProofError> {
    if factor == 0 {
        return Ok(());
    }
    for &(position, coefficient) in source {
        let previous = target.get(&position).copied();
        let next = (previous.unwrap_or(0) + factor * coefficient) % modulus;
        if next == 0 {
            target.remove(&position);
            continue;
        }
        if previous.is_none() {
            check_working_addition(target.len(), other_len, limit)?;
        }
        target.insert(position, next);
    }
    Ok(())
}

fn seed_order(left: &RawPairSeed, right: &RawPairSeed) -> std::cmp::Ordering {
    left.pair
        .interval
        .birth
        .total_cmp(&right.pair.interval.birth)
        .then(
            left.pair
                .interval
                .death
                .total_cmp(&right.pair.interval.death),
        )
        .then_with(|| pair_critical_order(&left.pair, &right.pair))
}

fn pair_critical_order(left: &ReplayPair, right: &ReplayPair) -> std::cmp::Ordering {
    left.birth
        .cmp(&right.birth)
        .then_with(|| match (&left.death, &right.death) {
            (Some(a), Some(b)) => a.cmp(b),
            (None, Some(_)) => std::cmp::Ordering::Greater,
            (Some(_), None) => std::cmp::Ordering::Less,
            (None, None) => std::cmp::Ordering::Equal,
        })
}

pub(crate) fn bar_bits_equal(left: ProofBar, right: ProofBar) -> bool {
    left.dimension == right.dimension
        && left.birth.to_bits() == right.birth.to_bits()
        && left.death.to_bits() == right.death.to_bits()
}

pub(crate) fn terminal_level(graph: &Graph, threshold: Option<f64>) -> f64 {
    let maximum = graph
        .edges
        .iter()
        .map(|edge| edge.value)
        .fold(0.0, f64::max);
    threshold.map_or(maximum, |value| value.min(maximum))
}

pub(crate) fn previous_float(value: f64) -> f64 {
    f64::from_bits(value.to_bits() - 1)
}

fn check_modulus(modulus: u32) -> Result<(), ProofError> {
    let value = modulus as u64;
    if value >= 32_768 || !is_prime(value) {
        return Err(ProofError::new(
            "replay modulus must be a prime below 32768",
        ));
    }
    Ok(())
}

fn check_threshold(threshold: Option<f64>) -> Result<(), ProofError> {
    let value = threshold.unwrap_or(f64::INFINITY);
    if value.is_nan() || value < 0.0 || (value == 0.0 && value.is_sign_negative()) {
        return Err(ProofError::new("replay threshold must be non-negative"));
    }
    Ok(())
}

struct DisjointSet {
    parent: Vec<usize>,
    rank: Vec<u8>,
}

impl DisjointSet {
    fn new(size: usize) -> Self {
        Self {
            parent: (0..size).collect(),
            rank: vec![0; size],
        }
    }

    fn find(&mut self, mut value: usize) -> usize {
        while self.parent[value] != value {
            let parent = self.parent[value];
            self.parent[value] = self.parent[parent];
            value = self.parent[value];
        }
        value
    }

    fn union(&mut self, left: usize, right: usize) -> bool {
        let mut left = self.find(left);
        let mut right = self.find(right);
        if left == right {
            return false;
        }
        if self.rank[left] < self.rank[right] {
            std::mem::swap(&mut left, &mut right);
        }
        self.parent[right] = left;
        if self.rank[left] == self.rank[right] {
            self.rank[left] += 1;
        }
        true
    }
}

#[cfg(test)]
mod tests {
    use super::{
        CocycleCheck, CocycleTerm, Complex, ReplayLimits, cochain_incidence, previous_float,
        replay_h1, terminal_level,
    };
    use crate::ProofLimits;
    use crate::proof::Graph;

    fn limits() -> ReplayLimits {
        ReplayLimits::from(ProofLimits::default())
    }

    fn graph(vertex_count: usize, edges: &[(usize, usize, f64)]) -> Graph {
        Graph::from_triplets(vertex_count, edges)
    }

    #[test]
    fn square_replay_keeps_one_threshold_relative_essential_seed() {
        let source = graph(4, &[(0, 1, 1.0), (0, 3, 1.0), (1, 2, 1.0), (2, 3, 1.0)]);
        let replay = replay_h1(&source, None, 2, limits()).unwrap();
        assert_eq!(replay.seeds.len(), 1);
        assert_eq!(replay.groups.len(), 1);
        let seed = &replay.seeds[0];
        assert_eq!(seed.pair.birth, [0, 1]);
        assert_eq!(seed.pair.death, None);
        assert_eq!(seed.scale.to_bits(), 1.0f64.to_bits());
        assert_eq!(
            seed.terms,
            vec![CocycleTerm {
                u: 0,
                v: 1,
                coefficient: 1,
            }]
        );
        assert_eq!(
            replay.groups[0].basis,
            vec![vec![CocycleTerm {
                u: 2,
                v: 3,
                coefficient: 1,
            }]]
        );
    }

    #[test]
    fn diagonal_replay_links_the_square_seed_to_a_triangle_death() {
        let source = graph(
            4,
            &[
                (0, 1, 1.0),
                (0, 2, 2.0),
                (0, 3, 1.0),
                (1, 2, 1.0),
                (2, 3, 1.0),
            ],
        );
        let replay = replay_h1(&source, None, 2, limits()).unwrap();
        assert_eq!(replay.seeds.len(), 1);
        let seed = &replay.seeds[0];
        assert_eq!(seed.pair.birth, [0, 1]);
        assert_eq!(seed.pair.death, Some([0, 1, 2]));
        assert_eq!(seed.pair.interval.birth.to_bits(), 1.0f64.to_bits());
        assert_eq!(seed.pair.interval.death.to_bits(), 2.0f64.to_bits());
        assert_eq!(seed.scale.to_bits(), previous_float(2.0).to_bits());
    }

    #[test]
    fn threshold_keeps_a_later_destroyer_out_of_an_essential_interval() {
        let source = graph(
            4,
            &[
                (0, 1, 1.0),
                (0, 2, 3.0),
                (0, 3, 1.0),
                (1, 2, 1.0),
                (2, 3, 1.0),
            ],
        );
        let replay = replay_h1(&source, Some(2.0), 2, limits()).unwrap();
        assert_eq!(replay.seeds.len(), 1);
        assert_eq!(replay.seeds[0].pair.death, None);
        assert_eq!(replay.seeds[0].scale.to_bits(), 2.0f64.to_bits());
    }

    #[test]
    fn equal_interval_seeds_form_one_ranked_canonical_group() {
        let source = graph(
            7,
            &[
                (0, 1, 1.0),
                (1, 2, 1.0),
                (2, 3, 1.0),
                (0, 3, 1.0),
                (0, 4, 1.0),
                (4, 5, 1.0),
                (5, 6, 1.0),
                (0, 6, 1.0),
            ],
        );
        let replay = replay_h1(&source, None, 3, limits()).unwrap();
        assert_eq!(replay.seeds.len(), 2);
        assert_eq!(replay.groups.len(), 1);
        assert_eq!(replay.groups[0].pairs.len(), 2);
        assert_eq!(replay.groups[0].basis.len(), 2);
        assert_ne!(replay.groups[0].class_ids[0], replay.groups[0].class_ids[1]);
    }

    #[test]
    fn incidence_budget_limits_triangle_storage() {
        let source = graph(3, &[(0, 1, 1.0), (0, 2, 1.0), (1, 2, 1.0)]);
        let bounded = ReplayLimits {
            max_terms: 2,
            ..limits()
        };
        assert!(replay_h1(&source, None, 2, bounded).is_err());
    }

    fn term_limit(max_terms: usize) -> ReplayLimits {
        ProofLimits {
            max_terms,
            ..ProofLimits::default()
        }
        .into()
    }

    #[test]
    fn basis_limit_counts_final_terms_across_groups() {
        let mut edges: Vec<_> = (2..8).flat_map(|v| [(0, v, 1.0), (1, v, 1.0)]).collect();
        let source = graph(8, &edges);
        // With tied births, the first row has five terms before the later pivots cancel four.
        let tied = replay_h1(&source, None, 3, term_limit(5)).unwrap();
        assert_eq!(tied.groups[0].basis.len(), 5);
        assert!(tied.groups[0].basis.iter().all(|row| row.len() == 1));

        let mut rows = tied.seeds.iter().map(|seed| seed.terms.as_slice());
        let mut remaining = 4;
        let error =
            super::basis::canonical_basis(&source, 3, 1.0, &mut rows, &mut remaining).unwrap_err();
        assert_eq!(error.message(), "replay basis terms exceed the limit");
        assert_eq!(rows.len(), 4);

        edges[0].2 = 2.0;
        let split = graph(8, &edges);
        let replay = replay_h1(&split, None, 3, term_limit(9)).unwrap();
        assert_eq!(replay.groups[0].basis.len(), 4);
        assert_eq!(replay.groups[1].basis[0].len(), 5);
        for limit in [5, 8] {
            let error = replay_h1(&split, None, 3, term_limit(limit)).unwrap_err();
            assert_eq!(error.message(), "replay basis terms exceed the limit");
        }
    }

    #[test]
    fn basis_limit_counts_a_shared_edge_in_each_final_row() {
        let source = graph(
            8,
            &[
                (0, 1, 2.0),
                (0, 2, 2.0),
                (0, 3, 1.0),
                (1, 6, 1.0),
                (2, 7, 1.0),
                (3, 4, 1.0),
                (3, 5, 1.0),
                (4, 6, 1.0),
                (5, 7, 1.0),
                (6, 7, 1.0),
            ],
        );
        let replay = replay_h1(&source, None, 3, term_limit(5)).unwrap();
        for row in &replay.groups[1].basis {
            assert_eq!(row.len(), 2);
            assert_eq!((row[1].u, row[1].v), (6, 7));
        }
        let error = replay_h1(&source, None, 3, term_limit(4)).unwrap_err();
        assert_eq!(error.message(), "replay basis terms exceed the limit");
    }

    #[test]
    fn replay_triangles_use_oriented_rows_in_filtration_order() {
        let graph = graph(
            4,
            &[
                (0, 1, 1.0),
                (0, 2, 1.0),
                (0, 3, 1.0),
                (1, 2, 1.0),
                (1, 3, 1.0),
                (2, 3, 1.0),
            ],
        );
        let complex = Complex::build(&graph, None, 6, 4).unwrap();
        let triangles: Vec<_> = complex
            .triangles
            .iter()
            .map(|triangle| triangle.vertices(&complex.edges))
            .collect();
        assert_eq!(triangles, [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]]);
        let incidence = cochain_incidence(&complex, 5, 12).unwrap();
        let row = |u, v| incidence[complex.edge_position((u, v)).unwrap()].as_slice();
        assert_eq!(row(0, 2), &[(1, 1), (3, 4)]);
        assert_eq!(row(1, 3), &[(0, 4), (2, 1)]);
        let mut terms = [1, 2, 3].map(|v| CocycleTerm {
            u: 0,
            v,
            coefficient: 1,
        });
        let mut check = CocycleCheck::new(&complex);
        check.check(1.0, &terms, 5).unwrap();
        assert!(check.check(1.0, &terms[..2], 5).is_err());
        check.check(1.0, &[], 5).unwrap();
        terms[1].coefficient = 2;
        assert!(check.check(1.0, &terms, 5).is_err());
    }

    #[test]
    fn terminal_level_caps_an_explicit_threshold_at_the_graph_maximum() {
        let graph = graph(3, &[(0, 1, 1.0), (1, 2, 5.0)]);
        assert_eq!(terminal_level(&graph, Some(3.0)), 3.0);
        assert_eq!(terminal_level(&graph, Some(7.0)), 5.0);
        assert_eq!(terminal_level(&graph, None), 5.0);
    }

    #[test]
    fn working_limit_counts_insertions_before_a_later_cancellation() {
        let add = |limit| -> Result<_, crate::ProofError> {
            let mut change = super::Sparse::from([(0, 1), (3, 1)]);
            let reducer = [(1, 1), (2, 1), (3, 1)];
            super::add_scaled(&mut change, &reducer, 4, 5, 1, limit)?;
            Ok(change)
        };
        assert_eq!(
            add(5).unwrap(),
            super::Sparse::from([(0, 1), (1, 4), (2, 4)])
        );
        let error = add(4).unwrap_err();
        assert_eq!(
            error.message(),
            "replay working column exceeds the term limit"
        );
    }

    #[test]
    fn cocycle_check_clears_support_across_a_scale_without_triangles() {
        let source = graph(
            4,
            &[
                (0, 1, 1.0),
                (0, 2, 1.0),
                (1, 2, 1.0),
                (1, 3, 2.0),
                (2, 3, 2.0),
            ],
        );
        let complex = Complex::build(&source, None, 5, 2).unwrap();
        let mut check = CocycleCheck::new(&complex);
        let term = |u, v, coefficient| CocycleTerm { u, v, coefficient };
        let first = [term(0, 1, 1), term(1, 2, 4)];
        check.check(1.0, &first, 5).unwrap();
        check.check(0.5, &[], 5).unwrap();
        check
            .check(2.0, &[term(1, 3, 1), term(2, 3, 1)], 5)
            .unwrap();
        let error = check.check(2.0, &first, 5).unwrap_err();
        assert_eq!(
            error.message(),
            "replay representative is not closed on triangle (1, 2, 3)"
        );
    }
}
