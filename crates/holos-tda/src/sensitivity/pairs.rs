use crate::distances::{Distances, LowerTriangle};
use crate::reduce::EdgeKey;
use crate::{
    Bar, Diagram, DistanceMatrix, Result, RipsParams, SparseDistanceMatrix, rips_persistence,
    rips_persistence_sparse,
};

/// An interval with the edges that give its endpoint values.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct EdgeBar {
    /// The interval in the original filtration.
    pub bar: Bar,
    /// The birth edge in increasing vertex order. H0 births have no edge.
    pub birth_edge: Option<[usize; 2]>,
    /// The death edge in increasing vertex order. Infinite deaths have no edge.
    pub death_edge: Option<[usize; 2]>,
}

/// A diagram with edge assignments and a bound on changes to the weights.
#[derive(Clone, Debug, PartialEq)]
pub struct EdgeDiagram {
    /// The same intervals and order as in the ordinary diagram.
    pub bars: Vec<EdgeBar>,
    /// A sufficient bound on the change of each finite edge weight.
    ///
    /// Keep the vertices, finite pairs, field, and threshold setting fixed.
    /// With `None`, recompute the default cutoff after changing the weights.
    /// If every weight changes by strictly less than this bound, each endpoint
    /// still uses the same edge. Compare the actual weights after rounding.
    /// The bound applies to distances, not point coordinates or loss values.
    ///
    /// The bound accounts for zero weights, gaps in edge order, and
    /// distances to a fixed cutoff. Dense inputs can omit comparisons
    /// between late edges once they cannot affect the diagram. Different
    /// representations or solver settings can give different bounds.
    /// The bound rounds down and can be zero.
    pub edge_radius: f64,
}

/// Assign a pair of vertices to each variable endpoint of a Rips diagram.
///
/// With a positive [edge radius](EdgeDiagram::edge_radius), each variable endpoint
/// is locally the weight of the indicated edge. Several endpoints can
/// use the same edge. H0 births stay at zero. An interval with infinite
/// death survives the cutoff or the entire filtration.
///
/// At a tie, edges enter in descending order of their larger vertex, then
/// of their smaller vertex. Each clique enters with its last edge. The
/// solver uses this order to break ties, restores the original weights,
/// and discards intervals of zero lifetime. This gives one assignment on
/// the labeled graph. It does not imply differentiability or identify a
/// basis class. For motion through a tie, see [`crate::rips_directional_sparse`].
///
/// The computation can store and sort all finite edges.
///
/// # Errors
///
/// The [ordinary solver](rips_persistence) limits apply. Breaking ties
/// requires an exactly representable `f64` rank for each admitted edge.
pub fn rips_edge_pairs(dist: &DistanceMatrix, params: &RipsParams) -> Result<EdgeDiagram> {
    crate::solver::validate_params(params)?;
    let mut rows = if params.max_dim == 0 {
        forest_pairs(dist, params)?
    } else {
        let cone = dist.enclosing_radius();
        if let Some(t) = params.threshold.filter(|&t| t < cone) {
            return ordered_pairs(dist, params, t, None);
        }
        full_pairs(dist, &without_threshold(params), cone)?
    };
    if let Some(t) = params.threshold.filter(|t| t.is_finite()) {
        // Restriction to t preserves the diagram while every endpoint stays below t.
        for row in &rows.bars {
            if row.death_edge.is_some() {
                rows.edge_radius = rows.edge_radius.min(difference(t.abs(), row.bar.death));
            }
        }
    }
    Ok(rows)
}

fn forest_pairs(dist: &DistanceMatrix, params: &RipsParams) -> Result<EdgeDiagram> {
    let diagram = rips_persistence(dist, params)?;
    if let Some(t) = params.threshold.filter(|t| t.is_finite()) {
        // An excluded edge could join two of the remaining components.
        if diagram
            .bars
            .iter()
            .filter(|b| b.is_essential())
            .nth(1)
            .is_some()
        {
            return ordered_pairs(dist, params, t, Some(diagram));
        }
    }
    let last = diagram.bars.iter().rev().find(|b| !b.is_essential());
    let through = last.map_or(0.0, |b| b.death);
    ordered_pairs(dist, &without_threshold(params), through, Some(diagram))
}

fn full_pairs(dist: &DistanceMatrix, params: &RipsParams, cone: f64) -> Result<EdgeDiagram> {
    if params.max_dim == 1 {
        if let Some(rows) = try_prefix(dist, params, cone)? {
            return Ok(rows);
        }
    }
    ordered_pairs(dist, params, cone, None)
}

fn ordered_pairs(
    dist: &DistanceMatrix,
    params: &RipsParams,
    through: f64,
    solved: Option<Diagram>,
) -> Result<EdgeDiagram> {
    let order = Order::new(dist, through, params.threshold.is_some())?;
    if let Some(rows) = order.try_small_h1(dist.len(), params) {
        return Ok(rows);
    }
    let diagram = order.solve_dense(dist, params, solved)?;
    Ok(order.assign(diagram))
}

fn try_prefix(
    dist: &DistanceMatrix,
    params: &RipsParams,
    cone: f64,
) -> Result<Option<EdgeDiagram>> {
    if params.engine != crate::Engine::Auto || params.collapse_edges || !cone.is_finite() {
        return Ok(None);
    }
    let count = dist.count_edges_at(cone);
    let mut gap = f64::INFINITY;
    let observe = |w, bound| gap = gap.min(difference(w, bound));
    let Some((graph, _)) = crate::scalar::prefix::h1_graph(dist, params, cone, count, observe)?
    else {
        return Ok(None);
    };
    let mut rows = rips_edge_pairs_sparse(&graph, params)?;
    if rows
        .bars
        .iter()
        .any(|r| r.bar.dim == 1 && r.bar.is_essential())
    {
        return Ok(None);
    }
    // Before the cone, each omitted edge must stay above the prefix
    // and the other edges of its covering triangle. Later edges must
    // stay above every edge incident to the cone point.
    let next = dist
        .edges_at(f64::INFINITY)
        .map(|(_, _, w)| w)
        .filter(|&w| w > cone)
        .fold(f64::INFINITY, f64::min);
    gap = gap.min(difference(next, cone));
    rows.edge_radius = rows.edge_radius.min(half(gap));
    Ok(Some(rows))
}

/// Assign endpoint edges on a sparse graph.
///
/// The [dense contract](rips_edge_pairs) applies. Omitted pairs remain absent.
pub fn rips_edge_pairs_sparse(
    dist: &SparseDistanceMatrix,
    params: &RipsParams,
) -> Result<EdgeDiagram> {
    crate::solver::validate_params(params)?;
    let order = Order::new(dist, params.threshold.unwrap_or(f64::INFINITY), true)?;
    if let Some(rows) = order.try_small_h1(dist.len(), params) {
        return Ok(rows);
    }
    let diagram = if order.refine {
        let triplets = order.edges.iter().enumerate().map(|(i, edge)| {
            let [u, v] = edge.vertices();
            (u, v, (i + 1) as f64)
        });
        let graph = SparseDistanceMatrix::from_triplet_iter(dist.len(), triplets)?;
        rips_persistence_sparse(&graph, &without_threshold(params))?
    } else {
        rips_persistence_sparse(dist, params)?
    };
    Ok(order.assign(diagram))
}

fn without_threshold(params: &RipsParams) -> RipsParams {
    RipsParams {
        threshold: None,
        ..params.clone()
    }
}

struct Order {
    edges: Vec<EdgeKey>,
    radius: f64,
    refine: bool,
}

impl Order {
    fn new(dist: &impl Distances, cutoff: f64, fixed: bool) -> Result<Self> {
        let (edges, above) = EdgeKey::through(dist, cutoff);
        let gap = edges
            .windows(2)
            .map(|pair| difference(pair[1].diameter(), pair[0].diameter()))
            .fold(f64::INFINITY, f64::min);
        let first = edges.first().map_or(f64::INFINITY, |e| e.diameter());
        let refine = first == 0.0 || gap == 0.0;
        if refine {
            super::check_rank(edges.len())?;
        }
        let boundary = cutoff_gap(&edges, cutoff, above, fixed);
        let radius = first.min(half(gap)).min(boundary);
        Ok(Self {
            edges,
            radius,
            refine,
        })
    }

    fn try_small_h1(&self, n: usize, params: &RipsParams) -> Option<EdgeDiagram> {
        use crate::scalar::small_h1;

        if !small_h1::eligible(n, params) {
            return None;
        }
        small_h1::solve(n, &self.edges, self.refine).map(|diagram| self.assign(diagram))
    }

    fn solve_dense(
        &self,
        dist: &DistanceMatrix,
        params: &RipsParams,
        solved: Option<Diagram>,
    ) -> Result<Diagram> {
        if !self.refine {
            return solved.map_or_else(|| rips_persistence(dist, params), Ok);
        }
        let n = dist.len();
        let mut matrix = vec![f64::INFINITY; n * (n - 1) / 2];
        for (i, edge) in self.edges.iter().enumerate() {
            matrix[edge.index() as usize] = (i + 1) as f64;
        }
        rips_persistence(
            &DistanceMatrix::from_condensed(matrix)?,
            &without_threshold(params),
        )
    }

    fn edge(&self, value: f64) -> EdgeKey {
        let i = if self.refine {
            value as usize - 1
        } else {
            self.edges
                .binary_search_by(|edge| edge.diameter().total_cmp(&value))
                .expect("a variable endpoint is an admitted edge weight")
        };
        self.edges[i]
    }

    fn assign(&self, diagram: Diagram) -> EdgeDiagram {
        let mut bars = Vec::with_capacity(diagram.bars.len());
        for mut bar in diagram.bars {
            let birth = (bar.dim > 0).then(|| self.edge(bar.birth));
            let death = (!bar.is_essential()).then(|| self.edge(bar.death));
            bar.birth = birth.map_or(0.0, EdgeKey::diameter);
            bar.death = death.map_or(f64::INFINITY, EdgeKey::diameter);
            if bar.birth < bar.death {
                bars.push(EdgeBar {
                    bar,
                    birth_edge: birth.map(EdgeKey::vertices),
                    death_edge: death.map(EdgeKey::vertices),
                });
            }
        }
        // Merging two birth levels can change the order of their deaths.
        if self.refine {
            bars.sort_by(|a, b| a.bar.canonical_cmp(&b.bar));
        }
        EdgeDiagram {
            bars,
            edge_radius: self.radius,
        }
    }
}

fn cutoff_gap(edges: &[EdgeKey], cutoff: f64, above: f64, fixed: bool) -> f64 {
    if cutoff.is_infinite() {
        return f64::INFINITY;
    }
    if !fixed {
        // The final join or the cone can move with the input weights.
        return half(difference(above, cutoff));
    }
    // A threshold of -0.0 must give a positive zero gap.
    let cutoff = cutoff.abs();
    let inside = edges
        .last()
        .map_or(f64::INFINITY, |e| difference(cutoff, e.diameter()));
    inside.min(difference(above, cutoff))
}

// For 0 <= b <= a, the FastTwoSum residual is negative exactly when
// rounding increased a - b. The bound must round toward zero.
fn difference(a: f64, b: f64) -> f64 {
    let d = a - b;
    if a.is_finite() && a - d < b {
        f64::from_bits(d.to_bits() - 1)
    } else {
        d
    }
}

fn half(d: f64) -> f64 {
    let h = d * 0.5;
    if h + h > d {
        f64::from_bits(h.to_bits() - 1)
    } else {
        h
    }
}
