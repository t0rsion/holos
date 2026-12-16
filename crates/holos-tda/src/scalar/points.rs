//! Direct point-cloud diagrams that need neither a matrix nor a graph.

use super::h0::{bar, prim};
use crate::distances::{FlatPoints, euclidean, forest_deaths, point_slice};
use crate::solver::check_indices;
use crate::{
    DenseStorage, Diagram, Engine, GraphFactorization, PointCloudStrategy, Result, RipsParams,
};

pub(super) fn automatic(dimensions: usize, params: &RipsParams) -> bool {
    dimensions != 0
        && !params.collapse_edges
        && params.engine == Engine::Auto
        && params.dense_storage == DenseStorage::Auto
}

pub(super) fn direct(cloud: &FlatPoints<'_>, params: &RipsParams) -> Result<Option<Diagram>> {
    let threshold = params.threshold.unwrap_or(f64::INFINITY);
    if let Some(plan) = PointPlan::select(cloud, params, None) {
        if params.max_dim != 0 {
            check_indices(cloud.len(), params)?;
        }
        return Ok(Some(plan.solve(threshold, None)));
    }
    let n = cloud.len();
    if !super::small_h1::eligible(n, params) {
        return Ok(None);
    }
    check_indices(n, params)?;
    // Without a cutoff, take every finite edge. If a finite enclosing
    // radius exists, all later levels have a cone point.
    let capacity = if threshold.is_finite() {
        n
    } else {
        n * (n - 1) / 2
    };
    let mut edges = Vec::with_capacity(capacity);
    cloud.for_each_edge(threshold, |v, u, w| {
        edges.push(crate::reduce::EdgeKey::new(u, v, w))
    });
    edges.sort_unstable();
    Ok(super::small_h1::solve(n, &edges, false))
}

pub(crate) enum PointPlan<'a> {
    Axis(Vec<f64>),
    Sites(Vec<&'a [f64]>),
    Tree(&'a [f64], usize),
    Prim(&'a [f64], usize),
}

impl<'a> PointPlan<'a> {
    /// Select a kernel for validated rows. The CLI also needs the edge
    /// count for an explicit cutoff and reports the graph builder's strategy.
    pub(crate) fn select(
        cloud: &'a FlatPoints<'_>,
        params: &RipsParams,
        counted: Option<PointCloudStrategy>,
    ) -> Option<Self> {
        let points = cloud.data();
        let dimensions = cloud.dimensions();
        if !direct_route(cloud, params, counted.is_some()) {
            return None;
        }
        if let Some(axis) = varying_axis(points, dimensions) {
            let mut xs: Vec<_> = points
                .chunks_exact(dimensions)
                .map(|row| row[axis])
                .collect();
            xs.sort_unstable_by(f64::total_cmp);
            return Some(Self::Axis(xs));
        }
        if params.threshold == Some(0.0) {
            let mut sites: Vec<_> = points.chunks_exact(dimensions).collect();
            // Finite coordinates compare lexicographically, with equal signed zeros.
            sites.sort_unstable_by(|a, b| a.partial_cmp(b).unwrap());
            return Some(Self::Sites(sites));
        }
        if params.max_dim != 0 {
            return None;
        }
        Self::forest_plan(cloud, params, counted)
    }

    fn forest_plan(
        cloud: &'a FlatPoints<'_>,
        params: &RipsParams,
        counted: Option<PointCloudStrategy>,
    ) -> Option<Self> {
        let points = cloud.data();
        let dimensions = cloud.dimensions();
        // A cutoff can prune entire subtrees, even on smaller clouds.
        let scan_limit = if params.threshold.is_some() { 64 } else { 128 };
        match (counted, dimensions) {
            // With a positive cutoff, let the parallel graph builder count the edges.
            (Some(_), _) if params.threads > 1 => None,
            (Some(PointCloudStrategy::Exhaustive), _) => Some(Self::Prim(points, dimensions)),
            (None, _) if cloud.len() <= scan_limit => Some(Self::Prim(points, dimensions)),
            (_, 0..=6) => Some(Self::Tree(points, dimensions)),
            (None, _) => Some(Self::Prim(points, dimensions)),
            _ => None,
        }
    }

    #[cfg(feature = "cli")]
    pub(crate) fn radius(&self) -> f64 {
        match self {
            Self::Axis(xs) => {
                let (lo, hi) = (xs[0], xs[xs.len() - 1]);
                xs.iter()
                    .map(|x| (x - lo).max(hi - x))
                    .fold(f64::INFINITY, f64::min)
            }
            Self::Tree(points, dimensions) | Self::Prim(points, dimensions) => {
                crate::distances::point_radius(points, *dimensions)
            }
            Self::Sites(_) => unreachable!("zero cutoff is explicit"),
        }
    }

    pub(crate) fn solve(self, threshold: f64, count: Option<&mut usize>) -> Diagram {
        match self {
            Self::Axis(xs) => line_diagram(xs, threshold.min(f64::MAX), count),
            Self::Sites(rows) => site_diagram(rows, count),
            Self::Tree(points, d) => {
                let deaths = forest_deaths(points, points.len() / d, d, threshold, count);
                let mut diagram = Diagram {
                    bars: deaths.into_iter().map(bar).collect(),
                };
                diagram.canonicalize();
                diagram
            }
            Self::Prim(points, d) => {
                let point = |i| point_slice(points, d, i);
                let mut edges = 0;
                // Prim visits each pair once when its first endpoint joins the tree.
                let result = prim(points.len() / d, threshold, |i, j| {
                    let weight = euclidean(point(i), point(j));
                    edges +=
                        usize::from(count.is_some() && weight.is_finite() && weight <= threshold);
                    weight
                });
                if let Some(count) = count {
                    *count = edges;
                }
                result
            }
        }
    }
}

fn direct_route(cloud: &FlatPoints<'_>, params: &RipsParams, counted: bool) -> bool {
    if !automatic(cloud.dimensions(), params) || cloud.len() == 0 {
        return false;
    }
    if params.max_dim == 0 && !counted {
        return true;
    }
    usize::BITS == 64 && (params.max_dim == 0 || params.factorization == GraphFactorization::Off)
}

fn varying_axis(points: &[f64], dimensions: usize) -> Option<usize> {
    let first = &points[..dimensions];
    let mut axis = None;
    for point in points.chunks_exact(dimensions).skip(1) {
        for (i, (a, b)) in point.iter().zip(first).enumerate() {
            if a != b {
                if axis.is_some_and(|j| j != i) {
                    return None;
                }
                axis = Some(i);
            }
        }
    }
    Some(axis.unwrap_or(0))
}

// Every admitted edge spans only admitted gaps. In each component the
// leftmost vertex has a clique of neighbors, so higher homology vanishes.
fn line_diagram(mut xs: Vec<f64>, threshold: f64, count: Option<&mut usize>) -> Diagram {
    if let Some(count) = count {
        let mut left = 0;
        *count = 0;
        for (right, &x) in xs.iter().enumerate() {
            while x - xs[left] > threshold {
                left += 1;
            }
            *count += right - left;
        }
    }
    xs.dedup();
    let mut bars = Vec::with_capacity(xs.len());
    bars.push(bar(f64::INFINITY));
    for pair in xs.windows(2) {
        let gap = pair[1] - pair[0];
        bars.push(bar(if gap <= threshold { gap } else { f64::INFINITY }));
    }
    let mut diagram = Diagram { bars };
    diagram.canonicalize();
    diagram
}

// At zero cutoff each group of equal rows is a simplex.
fn site_diagram(mut rows: Vec<&[f64]>, count: Option<&mut usize>) -> Diagram {
    if let Some(edges) = count {
        *edges = rows
            .chunk_by(|a, b| a == b)
            .map(|group| group.len() * (group.len() - 1) / 2)
            .sum();
    }
    rows.dedup();
    Diagram {
        bars: vec![bar(f64::INFINITY); rows.len()],
    }
}
