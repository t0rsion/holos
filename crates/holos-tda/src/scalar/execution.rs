use super::model::{Diagram, Engine, Result, RipsParams};
use super::points;
use super::routing::{graph_routes, may_route, resolved_threshold, square_selected};
use crate::classes::{self, ExplainedDiagram};
use crate::collapse;
use crate::distances;
use crate::distances::{DistanceMatrix, SparseDistanceMatrix};
use crate::factorization;
use crate::solver;

/// Reduce a dense input with the dense engine, from the storage form the
/// rule selects.
fn solve_dense(
    dist: &DistanceMatrix,
    params: &RipsParams,
    threshold: f64,
    edges: Option<usize>,
) -> Result<Diagram> {
    if square_selected(dist, params, threshold, edges) {
        return solver::compute(&dist.to_square(), params);
    }
    solver::compute(dist, params)
}

/// Reduce the thresholded graph of a dense input with the sparse engine.
/// The threshold passes explicitly: a sparse input keeps every listed edge
/// by default, while a dense one stops at the enclosing radius, so an
/// unset threshold here would change the filtration.
fn solve_thresholded(
    dist: &DistanceMatrix,
    params: &RipsParams,
    threshold: f64,
) -> Result<Diagram> {
    let sparse = dist.to_sparse_at(threshold)?;
    let mut inner = params.clone();
    inner.threshold = Some(threshold);
    factorization::compute_sparse(&sparse, &inner)
}

enum AutoStorage {
    Compact,
    Graph,
    Dense,
}

fn auto_storage(n: usize, edges: usize, params: &RipsParams) -> AutoStorage {
    if super::prefix::prefer_compact(n, edges, params) {
        AutoStorage::Compact
    } else if graph_routes(n, edges) {
        AutoStorage::Graph
    } else {
        AutoStorage::Dense
    }
}

fn solve_automatic(dist: &DistanceMatrix, params: &RipsParams, threshold: f64) -> Result<Diagram> {
    if super::small_h1::eligible(dist.len(), params) {
        return solver::compute(dist, params);
    }
    if !may_route(dist.len(), threshold) {
        return solve_dense(dist, params, threshold, None);
    }
    let edges = dist.count_edges_at(threshold);
    if let Some(diagram) = super::prefix::try_h1_prefix(dist, params, threshold, edges)? {
        return Ok(diagram);
    }
    match auto_storage(dist.len(), edges, params) {
        AutoStorage::Compact => super::prefix::try_compact_prefix(dist, params, threshold, edges)?
            .map_or_else(|| solver::compute(dist, params), Ok),
        AutoStorage::Graph => solve_thresholded(dist, params, threshold),
        AutoStorage::Dense => solve_dense(dist, params, threshold, Some(edges)),
    }
}

/// Solve at the explicit cutoff the reader used to pack the triangle.
#[cfg(feature = "cli")]
pub(crate) fn solve_clipped(
    dist: distances::clipped::Clipped,
    params: &RipsParams,
) -> Result<Diagram> {
    use distances::LowerTriangle;

    let threshold = dist.cutoff();
    debug_assert_eq!(params.threshold, Some(threshold));
    if params.engine == Engine::Auto {
        let n = dist.len();
        let edges = dist.num_edges();
        if super::small_h1::eligible(n, params)
            || !may_route(n, threshold)
            || !matches!(auto_storage(n, edges, params), AutoStorage::Graph)
        {
            return rips_persistence(&dist.into_dense()?, params);
        }
        if let Some(diagram) = super::prefix::try_h1_prefix(&dist, params, threshold, edges)? {
            return Ok(diagram);
        }
    }
    factorization::compute_sparse(&dist.into_graph()?, params)
}

/// Compute a Rips diagram from a row-major Euclidean point cloud.
///
/// Each point has `dimensions` finite coordinates. With automatic storage
/// and routing, H0 alone uses linear scratch space unless edge collapse is
/// enabled. It computes distances on demand for small clouds and for
/// points with more than six coordinates. Larger low-dimensional clouds
/// use a k-d tree.
///
/// If at most one coordinate varies, sorting that coordinate gives all
/// H0 deaths. At a zero cutoff, distinct points give the components.
/// Neither case has higher bars. On 64-bit targets, automatic runs
/// without factorization or collapse use these shortcuts at any dimension.
///
/// Small H1 problems over F2 can use the sorted edges directly.
/// With an explicit threshold, other requests build a threshold graph
/// unless the caller selects [`Engine::Dense`]. Without a threshold,
/// [`Engine::Auto`] can solve through H1 on a smaller graph if the samples
/// cover the bounding box closely enough to rule out later changes.
/// The remaining cases use [`DistanceMatrix::from_flat_points`].
pub fn rips_persistence_flat_points(
    points: &[f64],
    dimensions: usize,
    params: &RipsParams,
) -> Result<Diagram> {
    let cloud = validated_cloud(points, dimensions, params)?;
    if let Some(diagram) = points::direct(&cloud, params)? {
        return Ok(diagram);
    }
    if let Some(threshold) = params.threshold.filter(|_| params.engine != Engine::Dense) {
        let graph = crate::PointCloudGraph::from_cloud(
            &cloud,
            crate::PointCloudParams::new(threshold).with_threads(params.threads),
        )?;
        return rips_persistence_sparse(graph.matrix(), params);
    }
    if let Some(diagram) = super::prefix::try_cloud_prefix(&cloud, params)? {
        return Ok(diagram);
    }
    let dist = DistanceMatrix::from_cloud(&cloud, params.threads)?;
    rips_persistence(&dist, params)
}

fn validated_cloud<'a>(
    points: &'a [f64],
    dimensions: usize,
    params: &RipsParams,
) -> Result<distances::FlatPoints<'a>> {
    // Direct H0 checks coordinates first and accepts more vertices than a sparse graph.
    if params.max_dim == 0 && points::automatic(dimensions, params) {
        let cloud = distances::FlatPoints::borrow(points, dimensions)?;
        super::h0::validate(cloud.len(), params)?;
        return Ok(cloud);
    }
    solver::validate_params(params)?;
    let cloud = distances::FlatPoints::borrow(points, dimensions)?;
    if let Some(threshold) = params.threshold.filter(|_| params.engine != Engine::Dense) {
        distances::validate_graph_params(cloud.len(), threshold)?;
    }
    Ok(cloud)
}

/// Compute the Rips persistence diagram of a distance matrix.
///
/// [`RipsParams::engine`] selects the engine. A run that stays dense then
/// selects its storage form under [`RipsParams::dense_storage`]. A routed
/// run never converts the matrix. See [`crate::Engine`] and [`crate::DenseStorage`].
///
/// For H0 alone, a compact dense matrix uses a minimum spanning forest
/// with linear scratch space. Explicit sparse and square requests still
/// select the requested representation.
pub fn rips_persistence(dist: &DistanceMatrix, params: &RipsParams) -> Result<Diagram> {
    if params.collapse_edges {
        return collapse_and_solve(dist, params, |_| Ok(()));
    }
    if params.engine != Engine::Sparse && super::h0::compact(params) {
        return super::h0::dense(dist, params);
    }
    // The engine resolves the same threshold, so resolving it here and
    // handing it back adds no pass over the matrix.
    let threshold = resolved_threshold(dist, params);
    let mut resolved = params.clone();
    resolved.threshold = Some(threshold);
    match params.engine {
        Engine::Dense => solve_dense(dist, &resolved, threshold, None),
        Engine::Sparse => solve_thresholded(dist, params, threshold),
        Engine::Auto => solve_automatic(dist, &resolved, threshold),
    }
}

/// Compute a diagram and stable H1 classes from a dense distance matrix.
///
/// The explain path constructs the exact terminal graph, then uses the fixed
/// representative profile described by
/// [`crate::rips_persistence_with_classes_sparse`]. The ordinary compute path keeps
/// its dense and sparse routing choices.
pub fn rips_persistence_with_classes(
    dist: &DistanceMatrix,
    params: &RipsParams,
) -> Result<ExplainedDiagram> {
    if params.collapse_edges {
        return collapse_and_explain(dist, params, |_| Ok(()));
    }
    let threshold = resolved_threshold(dist, params);
    let sparse = dist.to_sparse_at(threshold)?;
    let mut fixed = params.clone();
    fixed.threshold = Some(threshold);
    classes::rips_persistence_with_classes_sparse(&sparse, &fixed)
}

/// Compute the Rips persistence diagram of a sparse distance matrix.
///
/// Pairs not listed in the input are absent at every scale. With no
/// threshold set, all listed edges enter the filtration.
pub fn rips_persistence_sparse(
    dist: &SparseDistanceMatrix,
    params: &RipsParams,
) -> Result<Diagram> {
    if params.collapse_edges {
        return collapse_and_solve(dist, params, |_| Ok(()));
    }
    factorization::compute_sparse(dist, params)
}

fn collapse_input(
    dist: &impl distances::Distances,
    params: &RipsParams,
) -> Result<(collapse::CollapsedRips, RipsParams)> {
    solver::validate_params(params)?;
    let collapsed = collapse::collapse_serial_in(dist, params.threshold)?;
    // The certificate binds the requested threshold. The inner reduction
    // uses the terminal level of the input before collapse.
    let mut inner = params.clone();
    inner.collapse_edges = false;
    inner.threshold = Some(collapsed.certificate.terminal_level());
    Ok((collapsed, inner))
}

pub(crate) fn collapse_and_solve(
    dist: &impl distances::Distances,
    params: &RipsParams,
    report: impl FnOnce(&collapse::CollapsedRips) -> Result<()>,
) -> Result<Diagram> {
    let (collapsed, inner) = collapse_input(dist, params)?;
    let diagram = factorization::compute_sparse(&collapsed.matrix, &inner)?;
    report(&collapsed)?;
    Ok(diagram)
}

pub(crate) fn collapse_and_explain(
    dist: &impl distances::Distances,
    params: &RipsParams,
    report: impl FnOnce(&collapse::CollapsedRips) -> Result<()>,
) -> Result<ExplainedDiagram> {
    let (collapsed, inner) = collapse_input(dist, params)?;
    let reduced = classes::classes_before_lift(&collapsed, &inner, dist.max_distance())?;
    let explained = classes::lift_h1_classes(&collapsed, reduced)?;
    report(&collapsed)?;
    Ok(explained)
}
