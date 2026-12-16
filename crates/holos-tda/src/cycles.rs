//! Homology representative cycles for the H1 bars of a Rips filtration.
//!
//! Every H1 bar gets one cycle over Z/p. A finite bar gets the reduced
//! boundary of its death triangle. An essential bar gets its birth edge plus
//! the path between its endpoints in the spanning forest of the dim-0
//! deaths.
//!
//! The cohomology engine finds the pairs. This module reduces the death
//! triangles on non-tree edges and checks each pivot against its pair.
//! It recovers the tree coefficients only for cycles it emits.

use std::cmp::Ordering;
use std::collections::BinaryHeap;

use rustc_hash::{FxBuildHasher, FxHashMap, FxHashSet};

use crate::classes::explained_diagram;
use crate::combinadic::BinomialTable;
use crate::distances::Distances;
use crate::reduce::{H1Capture, H1Pairs, RawH1Class};
use crate::simplex::Simplex;
use crate::{
    Diagram, DistanceMatrix, Error, ExplainedDiagram, Result, RipsParams, SparseDistanceMatrix,
};

#[cfg(test)]
mod tests;

/// One nonzero coefficient on an oriented edge of a cycle.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct CycleTerm {
    /// Lower endpoint. The edge is oriented from `u` to `v`.
    pub u: usize,
    /// Higher endpoint.
    pub v: usize,
    /// Coefficient in `1..modulus`.
    pub coefficient: u32,
}

/// A representative cycle of one H1 bar.
#[derive(Debug, Clone, PartialEq)]
pub struct HomologyCycle {
    /// Birth of the bar.
    pub birth: f64,
    /// Death of the bar, or `f64::INFINITY` for an essential bar.
    pub death: f64,
    /// The edge that creates the bar, as `(u, v)` with `u < v`. It is the
    /// latest edge of the cycle in filtration order, and its coefficient is
    /// one.
    pub birth_edge: (usize, usize),
    /// Nonzero terms in ascending endpoint order.
    pub terms: Vec<CycleTerm>,
}

/// A diagram and one cycle for each of its H1 bars.
#[derive(Debug, Clone)]
pub struct CycleDiagram {
    /// The full persistence diagram through the requested dimension.
    pub diagram: Diagram,
    /// One cycle per H1 bar, in the order of `diagram.in_dim(1)`.
    pub cycles: Vec<HomologyCycle>,
}

/// Compute a diagram and one homology cycle per H1 bar from a dense matrix.
///
/// The cycles are those of [`rips_cycles_sparse`] on the thresholded graph.
pub fn rips_cycles(dist: &DistanceMatrix, params: &RipsParams) -> Result<CycleDiagram> {
    let (sparse, inner) = thresholded_graph(dist, params)?;
    rips_cycles_sparse(&sparse, &inner)
}

/// Compute a diagram and one homology cycle per H1 bar from a sparse matrix.
///
/// The cycle of a bar has its birth edge as the latest edge, with
/// coefficient one, and it represents the bar's class at every scale in the
/// bar. For a finite bar it is a boundary at the death scale. A bar with
/// equal birth and death is not a bar, so it has no cycle.
///
/// Cycle reconstruction uses every H1 pair, including pairs with equal
/// birth and death. `params.max_dim` must be at least 1. Edge collapse is
/// not supported. The cycles need not be unique.
pub fn rips_cycles_sparse(
    matrix: &SparseDistanceMatrix,
    params: &RipsParams,
) -> Result<CycleDiagram> {
    solve_cycles(matrix, params, None)
}

/// Compute a diagram, stable H1 classes, and H1 cycles from a dense matrix.
///
/// With no threshold, the dense input uses its enclosing radius. See
/// [`rips_cycles_with_classes_sparse`] for the representative profile.
pub fn rips_cycles_with_classes(
    dist: &DistanceMatrix,
    params: &RipsParams,
) -> Result<(ExplainedDiagram, Vec<HomologyCycle>)> {
    let (sparse, inner) = thresholded_graph(dist, params)?;
    rips_cycles_with_classes_sparse(&sparse, &inner)
}

/// Compute a diagram, stable H1 classes, and H1 cycles from a sparse matrix.
///
/// The class and cycle producers share one cohomology reduction. The cycles
/// follow the order of `diagram.in_dim(1)`. See [`rips_cycles_sparse`] for
/// parameter constraints and cycle properties.
///
/// For a repeated interval, the cycles and canonical classes are two
/// independently ordered bases. A class need not pair nontrivially with
/// the cycle at the same position.
pub fn rips_cycles_with_classes_sparse(
    matrix: &SparseDistanceMatrix,
    params: &RipsParams,
) -> Result<(ExplainedDiagram, Vec<HomologyCycle>)> {
    let mut raw = Vec::new();
    let CycleDiagram { diagram, cycles } = solve_cycles(matrix, params, Some(&mut raw))?;
    let explained = explained_diagram(matrix, params.modulus, diagram, raw)?;
    Ok((explained, cycles))
}

fn thresholded_graph(
    dist: &DistanceMatrix,
    params: &RipsParams,
) -> Result<(SparseDistanceMatrix, RipsParams)> {
    check_params(params)?;
    let threshold = params.threshold.unwrap_or_else(|| dist.enclosing_radius());
    let sparse = dist.to_sparse_at(threshold)?;
    let mut inner = params.clone();
    inner.threshold = Some(threshold);
    Ok((sparse, inner))
}

fn solve_cycles(
    matrix: &SparseDistanceMatrix,
    params: &RipsParams,
    classes: Option<&mut Vec<RawH1Class>>,
) -> Result<CycleDiagram> {
    check_params(params)?;
    let capture = H1Capture {
        classes,
        keep_pairs: true,
    };
    let (diagram, pairs) = crate::solver::capture_h1(matrix, params, capture)?;
    let cycles = h1_cycles(matrix, params.modulus as u64, &pairs)?;
    check_bars(&diagram, &cycles)?;
    Ok(CycleDiagram { diagram, cycles })
}

fn check_params(params: &RipsParams) -> Result<()> {
    if params.max_dim < 1 {
        return Err(Error::InvalidInput(
            "H1 cycles require max_dim of at least 1".into(),
        ));
    }
    if params.collapse_edges {
        return Err(Error::InvalidInput(
            "H1 cycles do not support edge collapse".into(),
        ));
    }
    Ok(())
}

fn disagreement(detail: &str) -> Error {
    Error::InvalidInput(format!(
        "H1 cycle reduction disagrees with the pairing: {detail}"
    ))
}

/// A reduced column entry: the edge's filtration key and its coefficient.
type Term = (u128, u64);

/// The graph behind a cycle pass: distances, and the combinadic table for
/// edges and triangles.
struct Graph<'a, D: Distances> {
    dist: &'a D,
    bt: BinomialTable,
    n: usize,
}

impl<'a, D: Distances> Graph<'a, D> {
    fn new(dist: &'a D) -> Result<Self> {
        let n = dist.len();
        Ok(Self {
            dist,
            bt: BinomialTable::new(n, 3, 2)?,
            n,
        })
    }

    /// The edge `{u, v}` with `u < v`.
    fn edge(&self, u: usize, v: usize) -> Simplex {
        Simplex {
            diameter: self.dist.get(u, v),
            index: self.bt.get(v, 2) + u as u64,
        }
    }

    fn endpoints(&self, edge_index: u64) -> (usize, usize) {
        self.bt.unrank_edge(edge_index, self.n)
    }

    fn triangle(&self, index: u64, buffer: &mut Vec<usize>) -> [usize; 3] {
        self.bt.unrank(index, 2, self.n, buffer);
        [buffer[0], buffer[1], buffer[2]]
    }

    /// The signed triangle boundary restricted to non-tree edges.
    ///
    /// Each forest edge joins two components in filtration order. At that
    /// step it is a bridge, so it cannot be the latest edge of a cycle.
    /// All working columns are cycles. Deleting tree rows therefore keeps
    /// each pivot and its coefficient, including at ties.
    fn boundary(&self, forest: &Forest, p: u64, [a, b, c]: [usize; 3], out: &mut Vec<Term>) {
        out.clear();
        for (u, v, coefficient) in [(b, c, 1), (a, c, p - 1), (a, b, 1)] {
            if !forest.contains(u, v) {
                out.push((self.edge(u, v).filtration_key(), coefficient));
            }
        }
        out.sort_unstable_by_key(|term| term.0);
    }

    /// Lift a projected column to the unique cycle with birth coefficient one.
    fn cycle(
        &self,
        forest: &mut Forest,
        p: u64,
        birth: Simplex,
        death: f64,
        column: &[Term],
    ) -> Result<HomologyCycle> {
        let (u, v) = self.endpoints(birth.index);
        let mut terms = vec![CycleTerm {
            u,
            v,
            coefficient: 1,
        }];
        if column.len() == 1 {
            forest.close(u, v, p, &mut terms)?;
        } else {
            let (&(_, pivot), rest) = column.split_last().unwrap();
            let scale = inverse(pivot, p);
            terms.extend(rest.iter().map(|&(key, coefficient)| {
                let (u, v) = self.endpoints(!(key as u64));
                CycleTerm {
                    u,
                    v,
                    coefficient: (coefficient * scale % p) as u32,
                }
            }));
            forest.lift(p, &mut terms)?;
        }
        if terms[column.len()..]
            .iter()
            .any(|t| self.edge(t.u, t.v).filtration_key() > birth.filtration_key())
        {
            return Err(disagreement("a forest edge follows the cycle edge"));
        }
        terms.sort_unstable();
        Ok(HomologyCycle {
            birth: birth.diameter,
            death,
            birth_edge: (u, v),
            terms,
        })
    }
}

/// A triangle that kills a bar, with the edge it is paired to.
struct Death {
    triangle: Simplex,
    vertices: [usize; 3],
    edge: Simplex,
}

/// One cycle per H1 bar, in the order of the canonical diagram.
fn h1_cycles<D: Distances>(dist: &D, p: u64, pairs: &H1Pairs) -> Result<Vec<HomologyCycle>> {
    if pairs.columns.is_empty() {
        return Ok(Vec::new());
    }
    let graph = Graph::new(dist)?;
    let mut forest = Forest::new(&graph, pairs);
    let mut cycles = finite_cycles(&graph, &mut forest, p, pairs)?;
    if pairs.pivots.len() < pairs.columns.len() {
        cycles.extend(essential_cycles(&graph, &mut forest, p, pairs)?);
    }
    cycles.sort_by(|a, b| {
        a.birth
            .total_cmp(&b.birth)
            .then(a.death.total_cmp(&b.death))
            .then(a.birth_edge.cmp(&b.birth_edge))
    });
    Ok(cycles)
}

/// Return a cycle for each pair with positive persistence.
///
/// Cohomology reduces the anti-transpose of the boundary matrix. It gives
/// the same pairs as homology when both use `filtration_key` to break ties.
fn finite_cycles<D: Distances>(
    graph: &Graph<D>,
    forest: &mut Forest,
    p: u64,
    pairs: &H1Pairs,
) -> Result<Vec<HomologyCycle>> {
    let mut reducer = Reducer::new(p, pairs.pivots.len());
    let (mut work, mut spare) = (Vec::new(), Vec::new());
    let mut cycles = Vec::new();
    for death in reducer.sorted_deaths(graph, forest, pairs)? {
        graph.boundary(forest, p, death.vertices, &mut work);
        reducer.reduce(graph, forest, &death, &mut work, &mut spare)?;
        if death.triangle.diameter > death.edge.diameter {
            cycles.push(graph.cycle(forest, p, death.edge, death.triangle.diameter, &work)?);
        }
    }
    #[cfg(test)]
    tests::STORED_ENTRIES.with(|cell| cell.set(reducer.terms.len()));
    Ok(cycles)
}

enum Column {
    Raw(u64),
    Stored(usize),
}

struct Reducer {
    p: u64,
    terms: Vec<Term>,
    offsets: Vec<usize>,
    slot_of_low: FxHashMap<u128, Column>,
    buffer: Vec<usize>,
}

impl Reducer {
    fn new(p: u64, count: usize) -> Self {
        Self {
            p,
            terms: Vec::new(),
            offsets: vec![0],
            slot_of_low: FxHashMap::with_capacity_and_hasher(count, FxBuildHasher),
            buffer: Vec::new(),
        }
    }

    fn claim(&mut self, low: u128, column: Column) -> Result<()> {
        if self.slot_of_low.insert(low, column).is_some() {
            return Err(disagreement("the latest edge is not the paired edge"));
        }
        Ok(())
    }

    /// Sort only the deaths that may need cancellation.
    ///
    /// If the paired edge is already the latest edge and survives forest
    /// projection, no other column can own it. The boundary is reduced
    /// and the pair has zero persistence.
    fn sorted_deaths<D: Distances>(
        &mut self,
        graph: &Graph<D>,
        forest: &Forest,
        pairs: &H1Pairs,
    ) -> Result<Vec<Death>> {
        let mut deaths = Vec::new();
        for (&index, &(_, position)) in &pairs.pivots {
            let vertices = graph.triangle(index, &mut self.buffer);
            let [a, b, c] = vertices;
            let (latest, u, v) = [(a, b), (a, c), (b, c)]
                .map(|(u, v)| (graph.edge(u, v), u, v))
                .into_iter()
                .max_by_key(|(edge, _, _)| edge.filtration_key())
                .unwrap();
            let edge = pairs.columns[position];
            if latest.filtration_key() == edge.filtration_key() && !forest.contains(u, v) {
                self.claim(edge.filtration_key(), Column::Raw(index))?;
            } else {
                let diameter = latest.diameter;
                deaths.push(Death {
                    triangle: Simplex { diameter, index },
                    vertices,
                    edge,
                });
            }
        }
        deaths.sort_unstable_by_key(|death| death.triangle.filtration_key());
        Ok(deaths)
    }

    fn reduce<D: Distances>(
        &mut self,
        graph: &Graph<D>,
        forest: &Forest,
        death: &Death,
        work: &mut Vec<Term>,
        spare: &mut Vec<Term>,
    ) -> Result<()> {
        while let Some(&(low, coefficient)) = work.last() {
            let Some(owner) = self.slot_of_low.get_mut(&low) else {
                break;
            };
            let slot = match *owner {
                Column::Stored(slot) => slot,
                Column::Raw(index) => {
                    // A raw triangle has the diameter of its pivot. Check
                    // its order on first use. All later uses follow it.
                    let diameter = f64::from_bits((low >> 64) as u64);
                    let triangle = Simplex { diameter, index };
                    if triangle.filtration_key() >= death.triangle.filtration_key() {
                        return Err(disagreement("the latest edge is not the paired edge"));
                    }
                    let vertices = graph.triangle(index, &mut self.buffer);
                    graph.boundary(forest, self.p, vertices, spare);
                    let slot = self.offsets.len() - 1;
                    self.terms.extend_from_slice(spare);
                    self.offsets.push(self.terms.len());
                    *owner = Column::Stored(slot);
                    slot
                }
            };
            let column = &self.terms[self.offsets[slot]..self.offsets[slot + 1]];
            let pivot = column[column.len() - 1].1;
            let factor = (self.p - coefficient * inverse(pivot, self.p) % self.p) % self.p;
            add_scaled(spare, work, column, factor, self.p);
            std::mem::swap(work, spare);
        }
        let paired = death.edge.filtration_key();
        if work.last().map(|term| term.0) != Some(paired) {
            return Err(disagreement("the latest edge is not the paired edge"));
        }
        self.claim(paired, Column::Stored(self.offsets.len() - 1))?;
        self.terms.extend_from_slice(work);
        self.offsets.push(self.terms.len());
        Ok(())
    }
}

/// Write `a + factor * b` into `out`. Both columns are sorted by key, and
/// zero sums drop.
fn add_scaled(out: &mut Vec<Term>, a: &[Term], b: &[Term], factor: u64, p: u64) {
    out.clear();
    let (mut i, mut j) = (0, 0);
    while i < a.len() && j < b.len() {
        match a[i].0.cmp(&b[j].0) {
            Ordering::Less => {
                out.push(a[i]);
                i += 1;
            }
            Ordering::Greater => {
                out.push((b[j].0, b[j].1 * factor % p));
                j += 1;
            }
            Ordering::Equal => {
                let sum = (a[i].1 + b[j].1 * factor) % p;
                if sum != 0 {
                    out.push((a[i].0, sum));
                }
                i += 1;
                j += 1;
            }
        }
    }
    out.extend_from_slice(&a[i..]);
    out.extend(b[j..].iter().map(|&(key, c)| (key, c * factor % p)));
}

/// Return a^(p-2) mod p, the inverse of a by Fermat's little theorem.
fn inverse(a: u64, p: u64) -> u64 {
    let (mut base, mut exponent, mut result) = (a % p, p - 2, 1u64);
    while exponent > 0 {
        if exponent & 1 == 1 {
            result = result * base % p;
        }
        base = base * base % p;
        exponent >>= 1;
    }
    result
}

/// The cycle of every column that no death triangle pairs.
fn essential_cycles<D: Distances>(
    graph: &Graph<D>,
    forest: &mut Forest,
    p: u64,
    pairs: &H1Pairs,
) -> Result<Vec<HomologyCycle>> {
    let paired: FxHashSet<usize> = pairs
        .pivots
        .values()
        .map(|&(_, position)| position)
        .collect();
    let mut cycles = Vec::new();
    for (position, &edge) in pairs.columns.iter().enumerate() {
        if !paired.contains(&position) {
            let column = [(edge.filtration_key(), 1)];
            cycles.push(graph.cycle(forest, p, edge, f64::INFINITY, &column)?);
        }
    }
    Ok(cycles)
}

/// Adjacency lists of the dim-0 forest, in filtration order.
fn forest_neighbors<D: Distances>(graph: &Graph<D>, pairs: &H1Pairs) -> Vec<Vec<usize>> {
    let mut neighbors = vec![Vec::new(); graph.n];
    for &edge in &pairs.tree_edges {
        let (u, v) = graph.endpoints(edge);
        neighbors[u].push(v);
        neighbors[v].push(u);
    }
    neighbors
}

/// The spanning forest of the dim-0 deaths, rooted in each component.
///
/// The forest edges are the edges that are not dim-1 columns. The dim-0
/// walk takes edges in filtration order and keeps an edge exactly when it
/// joins two components. Every other edge becomes a column, because the
/// run has no apparent pairs. Each column edge then closes a cycle with the
/// unique forest path between its endpoints, and every edge of that path
/// precedes the column edge.
struct Forest {
    parent: Vec<usize>,
    depth: Vec<usize>,
    /// Pending contributions to the tree boundary, deepest vertices first.
    pending: BinaryHeap<(usize, usize, u64)>,
}

impl Forest {
    fn contains(&self, u: usize, v: usize) -> bool {
        self.parent[u] == v || self.parent[v] == u
    }

    fn new<D: Distances>(graph: &Graph<D>, pairs: &H1Pairs) -> Self {
        let neighbors = forest_neighbors(graph, pairs);
        let mut parent: Vec<usize> = (0..graph.n).collect();
        let mut depth = vec![0; graph.n];
        let mut seen = vec![false; graph.n];
        let mut stack = Vec::new();
        for root in 0..graph.n {
            if seen[root] {
                continue;
            }
            seen[root] = true;
            stack.push(root);
            while let Some(x) = stack.pop() {
                for &y in &neighbors[x] {
                    if !seen[y] {
                        seen[y] = true;
                        parent[y] = x;
                        depth[y] = depth[x] + 1;
                        stack.push(y);
                    }
                }
            }
        }
        Self {
            parent,
            depth,
            pending: BinaryHeap::new(),
        }
    }

    /// Close the single edge `u -> v` along the path from `v` to `u`.
    fn close(&self, mut u: usize, mut v: usize, p: u64, terms: &mut Vec<CycleTerm>) -> Result<()> {
        while u != v {
            if self.depth[u] > self.depth[v] {
                u = self.step(u, 1, p, terms)?;
            } else {
                v = self.step(v, p - 1, p, terms)?;
            }
        }
        Ok(())
    }

    /// The tree boundary must cancel the non-tree boundary. Its sum over a
    /// subtree is the coefficient from parent to child. Processing deeper
    /// vertices first makes this sum final when the vertex leaves the heap.
    fn lift(&mut self, p: u64, terms: &mut Vec<CycleTerm>) -> Result<()> {
        for term in terms.iter() {
            let c = u64::from(term.coefficient);
            self.pending.push((self.depth[term.u], term.u, c));
            self.pending.push((self.depth[term.v], term.v, p - c));
        }
        while let Some((_, x, mut sum)) = self.pending.pop() {
            while self.pending.peek().is_some_and(|&(_, y, _)| y == x) {
                sum = (sum + self.pending.pop().unwrap().2) % p;
            }
            if sum != 0 {
                let parent = self.step(x, sum, p, terms)?;
                self.pending.push((self.depth[parent], parent, sum));
            }
        }
        Ok(())
    }

    /// Append the parent-to-child coefficient in increasing endpoint order.
    fn step(
        &self,
        child: usize,
        coefficient: u64,
        p: u64,
        terms: &mut Vec<CycleTerm>,
    ) -> Result<usize> {
        let parent = self.parent[child];
        if parent == child {
            return Err(disagreement("a cycle edge joins two components"));
        }
        let c = if parent < child {
            coefficient
        } else {
            p - coefficient
        };
        terms.push(CycleTerm {
            u: parent.min(child),
            v: parent.max(child),
            coefficient: c as u32,
        });
        Ok(parent)
    }
}

/// Require one cycle per H1 bar, with the bar's exact birth and death.
fn check_bars(diagram: &Diagram, cycles: &[HomologyCycle]) -> Result<()> {
    let matches = diagram.in_dim(1).count() == cycles.len()
        && diagram.in_dim(1).zip(cycles).all(|(bar, cycle)| {
            bar.birth.to_bits() == cycle.birth.to_bits()
                && bar.death.to_bits() == cycle.death.to_bits()
        });
    if matches {
        Ok(())
    } else {
        Err(disagreement("the cycles do not match the H1 bars"))
    }
}
