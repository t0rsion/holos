mod cover;
mod forest;

pub(crate) use forest::forest_deaths;
#[cfg(feature = "cli")]
pub(crate) use forest::point_radius;
use rayon::prelude::*;

use super::construction::{FlatPoints, euclidean, point_slice, validate_graph_params};
use super::sparse::SparseDistanceMatrix;
use crate::Result;

/// Kernel used to build an exact threshold graph from points.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[non_exhaustive]
pub enum PointCloudStrategy {
    /// Use the k-d tree for at most 12 coordinates at a finite threshold.
    /// Use the exhaustive kernel otherwise.
    #[default]
    Auto,
    /// Use an exact k-d-tree radius join.
    KdTree,
    /// Test every unordered pair without storing a dense matrix.
    Exhaustive,
}

/// Parameters for exact threshold-graph construction from points.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct PointCloudParams {
    /// Largest retained Euclidean distance. Must be non-negative and not
    /// NaN. Positive infinity retains every pair with a finite distance.
    pub threshold: f64,
    /// Worker threads. Zero and one both run serially.
    pub threads: usize,
    /// Construction kernel. Default [`PointCloudStrategy::Auto`].
    pub strategy: PointCloudStrategy,
}

impl PointCloudParams {
    /// Build parameters for `threshold` with one worker and automatic
    /// routing.
    pub fn new(threshold: f64) -> Self {
        Self {
            threshold,
            threads: 1,
            strategy: PointCloudStrategy::Auto,
        }
    }

    /// Set the worker count. Zero and one both run serially.
    pub fn with_threads(mut self, threads: usize) -> Self {
        self.threads = threads;
        self
    }

    /// Force a construction kernel.
    pub fn with_strategy(mut self, strategy: PointCloudStrategy) -> Self {
        self.strategy = strategy;
        self
    }

    pub(crate) fn resolved_strategy(self, dimensions: usize) -> PointCloudStrategy {
        match self.strategy {
            PointCloudStrategy::Auto if dimensions <= 12 && self.threshold.is_finite() => {
                PointCloudStrategy::KdTree
            }
            PointCloudStrategy::Auto => PointCloudStrategy::Exhaustive,
            strategy => strategy,
        }
    }
}

/// Counters from exact threshold-graph construction.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PointCloudStats {
    /// Points in the input.
    pub points: usize,
    /// Coordinates per point.
    pub dimensions: usize,
    /// Unordered pairs tested for distance, including early rejections.
    pub distance_evaluations: u64,
    /// Edges retained at the threshold.
    pub edges: usize,
    /// Kernel selected after automatic routing.
    pub strategy: PointCloudStrategy,
}

/// Exact threshold graph from a point cloud, with construction counters.
#[derive(Debug, Clone)]
pub struct PointCloudGraph {
    matrix: SparseDistanceMatrix,
    stats: PointCloudStats,
}

impl PointCloudGraph {
    /// Build the exact Euclidean threshold graph of a row-major flat point
    /// cloud with `dimensions` coordinates per point.
    ///
    /// This function does not allocate a dense distance matrix. Both kernels
    /// use the same scaled Euclidean calculation as
    /// [`super::DistanceMatrix::from_flat_points`]. The graph is bit-identical at
    /// every worker count and under both forced strategies.
    pub fn build_flat(points: &[f64], dimensions: usize, params: PointCloudParams) -> Result<Self> {
        Self::from_cloud(&FlatPoints::borrow(points, dimensions)?, params)
    }

    /// Build the exact Euclidean threshold graph of `points`.
    ///
    /// This function does not allocate a dense distance matrix. Both kernels
    /// use the same scaled Euclidean calculation as
    /// [`super::DistanceMatrix::from_points`]. The graph is bit-identical at every
    /// worker count and under both forced strategies.
    pub fn build(points: &[Vec<f64>], params: PointCloudParams) -> Result<Self> {
        Self::from_cloud(&FlatPoints::flatten(points)?, params)
    }

    pub(crate) fn from_cloud(cloud: &FlatPoints<'_>, params: PointCloudParams) -> Result<Self> {
        let n = cloud.len();
        let dimensions = cloud.dimensions();
        let points = cloud.data();
        validate_graph_params(n, params.threshold)?;
        let strategy = params.resolved_strategy(dimensions);
        let rows = build_threshold_rows(points, n, dimensions, params, strategy)?;
        let distance_evaluations = rows.iter().fold(0u64, |total, row| {
            total.saturating_add(row.evaluations as u64)
        });
        let matrix = threshold_matrix(&rows)?;
        let stats = PointCloudStats {
            points: n,
            dimensions,
            distance_evaluations,
            edges: matrix.num_edges(),
            strategy,
        };
        Ok(Self { matrix, stats })
    }

    /// The exact sparse distance matrix.
    pub fn matrix(&self) -> &SparseDistanceMatrix {
        &self.matrix
    }

    /// Consume the result and return its sparse matrix.
    pub fn into_matrix(self) -> SparseDistanceMatrix {
        self.matrix
    }

    /// Construction counters.
    pub fn stats(&self) -> PointCloudStats {
        self.stats
    }
}

#[derive(Default)]
struct ThresholdRow {
    edges: Vec<(usize, f64)>,
    evaluations: usize,
}

fn threshold_matrix(rows: &[ThresholdRow]) -> Result<SparseDistanceMatrix> {
    SparseDistanceMatrix::from_sorted_lower_edges(rows.len(), || {
        rows.iter()
            .enumerate()
            .flat_map(|(i, row)| row.edges.iter().map(move |&(j, distance)| (i, j, distance)))
    })
}

fn build_threshold_rows(
    points: &[f64],
    n: usize,
    dimensions: usize,
    params: PointCloudParams,
    strategy: PointCloudStrategy,
) -> Result<Vec<ThresholdRow>> {
    let build = |workers| {
        let tree = (strategy == PointCloudStrategy::KdTree && dimensions > 0)
            .then(|| build_kd_tree(points, n, dimensions, workers));
        let row = |i| match &tree {
            Some(nodes) => kd_row(nodes, points, dimensions, i, params.threshold).0,
            None => exhaustive_row(points, dimensions, i, params.threshold),
        };
        if workers == 1 {
            (0..n).map(row).collect()
        } else {
            (0..n).into_par_iter().map(row).collect()
        }
    };
    if params.threads <= 1 || n < 2 {
        return Ok(build(1));
    }
    let pool = crate::budget::thread_pool(params.threads)?;
    Ok(pool.install(|| build(params.threads)))
}

fn exhaustive_row(points: &[f64], dimensions: usize, i: usize, threshold: f64) -> ThresholdRow {
    let mut row = ThresholdRow {
        edges: Vec::new(),
        evaluations: i,
    };
    scan_row(points, dimensions, i, threshold, |j, w| {
        row.edges.push((j, w))
    });
    row
}

impl FlatPoints<'_> {
    pub(crate) fn for_each_edge(&self, threshold: f64, mut emit: impl FnMut(usize, usize, f64)) {
        for v in 1..self.len() {
            scan_row(self.data(), self.dimensions(), v, threshold, |u, w| {
                emit(v, u, w)
            });
        }
    }
}

fn scan_row(
    points: &[f64],
    dimensions: usize,
    i: usize,
    threshold: f64,
    mut emit: impl FnMut(usize, f64),
) {
    let point_i = point_slice(points, dimensions, i);
    let square = threshold * threshold;
    let screen = dimensions > 12 && square.is_normal();
    let limit = square * (1.0 + 256.0 * f64::EPSILON);
    for j in 0..i {
        let point_j = point_slice(points, dimensions, j);
        if screen && prefix_squared(point_i, point_j) > limit {
            continue;
        }
        let distance = euclidean(point_i, point_j);
        if distance.is_finite() && distance <= threshold {
            emit(j, distance);
        }
    }
}

// Both sums use the same rounded differences. Later coordinates can
// only increase the scaled sum. With at most 32 terms, 256 epsilons
// cover rounding in both sums, including one least subnormal per raw
// square when the squared threshold is normal.
#[inline]
fn prefix_squared(a: &[f64], b: &[f64]) -> f64 {
    let mut lanes = [0.0; 4];
    for (x, y) in a.chunks_exact(4).zip(b.chunks_exact(4)).take(8) {
        for k in 0..4 {
            let delta = x[k] - y[k];
            lanes[k] += delta * delta;
        }
    }
    (lanes[0] + lanes[1]) + (lanes[2] + lanes[3])
}

struct KdNode {
    point: usize,
    axis: usize,
}

fn kd_tree(points: &[f64], n: usize, dimensions: usize) -> Vec<KdNode> {
    build_kd_tree(points, n, dimensions, 1)
}

fn build_kd_tree(points: &[f64], n: usize, dimensions: usize, workers: usize) -> Vec<KdNode> {
    let mut nodes: Vec<_> = (0..n).map(|point| KdNode { point, axis: 0 }).collect();
    partition(points, dimensions, &mut nodes, workers);
    nodes
}

/// Place each pivot between its two subtrees.
fn partition(points: &[f64], dimensions: usize, nodes: &mut [KdNode], workers: usize) {
    if nodes.len() < 2 {
        return;
    }
    let axis = if dimensions == 1 {
        0
    } else {
        (0..dimensions)
            .map(|axis| {
                let (lo, hi) = coordinate_bounds(points, dimensions, nodes, axis);
                (hi - lo, axis)
            })
            .max_by(|&(left, a), &(right, b)| left.total_cmp(&right).then_with(|| b.cmp(&a)))
            .expect("a k-d-tree point has coordinates")
            .1
    };
    let middle = nodes.len() / 2;
    let (lower, pivot, upper) = nodes.select_nth_unstable_by(middle, |a, b| {
        points[a.point * dimensions + axis]
            .total_cmp(&points[b.point * dimensions + axis])
            .then(a.point.cmp(&b.point))
    });
    pivot.axis = axis;
    // Round up so an odd worker count still gets enough subtrees.
    let split = |child: &mut [KdNode]| partition(points, dimensions, child, workers.div_ceil(2));
    if workers > 1 && upper.len() > 1 {
        rayon::join(|| split(lower), || split(upper));
    } else {
        split(lower);
        split(upper);
    }
}

fn query_lower(
    nodes: &[KdNode],
    points: &[f64],
    query: usize,
    query_point: &[f64],
    threshold: f64,
    row: &mut ThresholdRow,
) -> usize {
    visit_kd(nodes, points, query_point, &mut |point, pivot, gap| {
        if gap > threshold {
            return false;
        }
        if point < query {
            row.evaluations += 1;
            let distance = euclidean(query_point, pivot);
            if distance.is_finite() && distance <= threshold {
                row.edges.push((point, distance));
            }
        }
        true
    })
}

// The visitor decides whether to search the far side after testing the pivot.
// Count all visited nodes, including pivots above the query index.
fn visit_kd(
    nodes: &[KdNode],
    points: &[f64],
    query_point: &[f64],
    visit: &mut impl FnMut(usize, &[f64], f64) -> bool,
) -> usize {
    let (lower, rest) = nodes.split_at(nodes.len() / 2);
    let Some((node, upper)) = rest.split_first() else {
        return 0;
    };
    let pivot = point_slice(points, query_point.len(), node.point);
    let delta = query_point[node.axis] - pivot[node.axis];
    if nodes.len() == 1 {
        visit(node.point, pivot, delta.abs());
        return 1;
    }
    let (near, far) = if delta < 0.0 {
        (lower, upper)
    } else {
        (upper, lower)
    };
    let mut visited = 1 + visit_kd(near, points, query_point, visit);
    if visit(node.point, pivot, delta.abs()) {
        visited += visit_kd(far, points, query_point, visit);
    }
    visited
}

fn coordinate_bounds(
    points: &[f64],
    dimensions: usize,
    nodes: &[KdNode],
    axis: usize,
) -> (f64, f64) {
    let mut low = f64::INFINITY;
    let mut high = f64::NEG_INFINITY;
    for node in nodes {
        let value = points[node.point * dimensions + axis];
        low = low.min(value);
        high = high.max(value);
    }
    (low, high)
}

fn kd_row(
    nodes: &[KdNode],
    points: &[f64],
    dimensions: usize,
    i: usize,
    threshold: f64,
) -> (ThresholdRow, usize) {
    let mut row = ThresholdRow::default();
    let query = point_slice(points, dimensions, i);
    let visited = query_lower(nodes, points, i, query, threshold, &mut row);
    row.edges.sort_unstable_by_key(|&(j, _)| j);
    (row, visited)
}
