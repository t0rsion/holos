//! Python bindings for source-bound persistent classes and coordinates.

mod check;

use pyo3::prelude::*;

use holos_tda::CriticalPair;
use holos_tda::persistent_class_artifact::PersistentClassArtifact;
use holos_tda::persistent_coordinate_artifact::PersistentCoordinateArtifact;

use super::circular::{circular_params, integral_terms};
use super::common::*;

type CycleRecord = Vec<(usize, usize, u32)>;
type ChainRecord = Vec<(Vec<usize>, u32)>;
type GraphInput<'a> = (&'a str, &'a [u8], usize, usize);
type SelectedCoordinateRecord = (
    Vec<f64>,
    u32,
    u64,
    f64,
    f64,
    f64,
    usize,
    Vec<(usize, usize, i64)>,
    Vec<f64>,
    f64,
);
type PersistentResult = (
    Vec<u8>,
    Option<f64>,
    ScalarClassRecord,
    CriticalRecord,
    CycleRecord,
    ChainRecord,
    Option<SelectedCoordinateRecord>,
);

pub(crate) fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    check::register(module)?;
    module.add_function(wrap_pyfunction!(persistent_class_artifact, module)?)?;
    module.add_function(wrap_pyfunction!(persistent_coordinate_artifact, module)?)
}

#[pyfunction]
#[pyo3(signature = (source, data, n, count, max_dim, threshold, modulus, threads, space_index, basis_index, *, persistent_class=None))]
#[allow(clippy::too_many_arguments)]
fn persistent_class_artifact(
    py: Python<'_>,
    source: &str,
    data: &[u8],
    n: usize,
    count: usize,
    max_dim: usize,
    threshold: Option<f64>,
    modulus: Option<u32>,
    threads: usize,
    space_index: usize,
    basis_index: usize,
    persistent_class: Option<PersistentClassInput>,
) -> PyResult<PersistentResult> {
    py.detach(|| {
        let class = build_class(
            (source, data, n, count),
            (max_dim, threshold, modulus, threads),
            (space_index, basis_index),
            persistent_class,
            2,
        )?;
        let bytes = class
            .encode(CertificateLimits::default())
            .map_err(display_err)?;
        persistent_result(bytes, &class, None)
    })
}

#[pyfunction]
#[pyo3(signature = (source, data, n, count, max_dim, threshold, modulus, tolerance, max_iterations, threads, space_index, basis_index, integral_lift, *, persistent_class=None))]
#[allow(clippy::too_many_arguments)]
fn persistent_coordinate_artifact(
    py: Python<'_>,
    source: &str,
    data: &[u8],
    n: usize,
    count: usize,
    max_dim: usize,
    threshold: Option<f64>,
    modulus: Option<u32>,
    tolerance: f64,
    max_iterations: usize,
    threads: usize,
    space_index: usize,
    basis_index: usize,
    integral_lift: Option<Vec<(usize, usize, i64)>>,
    persistent_class: Option<PersistentClassInput>,
) -> PyResult<PersistentResult> {
    py.detach(|| {
        let class = build_class(
            (source, data, n, count),
            (max_dim, threshold, modulus, threads),
            (space_index, basis_index),
            persistent_class,
            47,
        )?;
        let integral = integral_lift.map(integral_terms);
        let params = circular_params(tolerance, max_iterations);
        let coordinate = PersistentCoordinateArtifact::build(&class, params, integral.as_deref())
            .map_err(to_err)?;
        let bytes = coordinate
            .encode(CertificateLimits::default())
            .map_err(display_err)?;
        persistent_result(
            bytes,
            coordinate.class_artifact(),
            Some(selected_coordinate_record(&coordinate)),
        )
    })
}

fn build_class(
    source: GraphInput<'_>,
    (max_dim, threshold, modulus, threads): (usize, Option<f64>, Option<u32>, usize),
    (space_index, basis_index): (usize, usize),
    persistent_class: Option<PersistentClassInput>,
    default_modulus: u32,
) -> PyResult<PersistentClassArtifact> {
    let record = persistent_class
        .map(persistent_class_from_input)
        .transpose()
        .map_err(to_err)?;
    let modulus = modulus
        .or(record.as_ref().map(|class| class.cocycle.modulus))
        .unwrap_or(default_modulus);
    let mut params = RipsParams::new(max_dim)
        .with_modulus(modulus)
        .with_threads(threads);
    params.threshold = threshold;
    let limits = CertificateLimits::default();
    let graph = persistent_graph(source, &mut params, record.is_some(), limits).map_err(to_err)?;
    match record {
        Some(class) => PersistentClassArtifact::build_for_class(&graph, &params, &class, limits),
        None => PersistentClassArtifact::build(&graph, &params, space_index, basis_index, limits),
    }
    .map_err(display_err)
}

fn persistent_result(
    bytes: Vec<u8>,
    artifact: &PersistentClassArtifact,
    coordinate: Option<SelectedCoordinateRecord>,
) -> PyResult<PersistentResult> {
    Ok((
        bytes,
        artifact.threshold(),
        class_record(artifact.class()).map_err(to_err)?,
        critical_pair_record(artifact.critical_pair()),
        artifact
            .cycle()
            .iter()
            .map(|term| (term.u, term.v, term.coefficient))
            .collect(),
        artifact
            .bounding_chain()
            .iter()
            .map(|term| (term.vertices.to_vec(), term.coefficient))
            .collect(),
        coordinate,
    ))
}

fn critical_pair_record(pair: &CriticalPair) -> CriticalRecord {
    (
        pair.birth.vertices.clone(),
        pair.birth.value,
        pair.death
            .as_ref()
            .map(|simplex| (simplex.vertices.clone(), simplex.value)),
    )
}

fn selected_coordinate_record(artifact: &PersistentCoordinateArtifact) -> SelectedCoordinateRecord {
    (
        artifact.phase().to_vec(),
        artifact.field_multiplier(),
        artifact.divisibility(),
        artifact.energy(),
        artifact.max_residual(),
        artifact.relative_residual(),
        artifact.iterations(),
        artifact
            .integral()
            .iter()
            .map(|term| (term.u, term.v, term.coefficient))
            .collect(),
        artifact.potential().to_vec(),
        artifact.tolerance(),
    )
}

fn persistent_graph(
    input: GraphInput<'_>,
    params: &mut RipsParams,
    selected: bool,
    limits: CertificateLimits,
) -> holos_tda::Result<SparseDistanceMatrix> {
    PersistentClassArtifact::check_parameters(params, limits)?;
    let (source, _, n, count) = input;
    let n = if source == "condensed" {
        condensed_vertices(count)?
    } else {
        n
    };
    let radius = selected && source != "sparse";
    let stored = params.threshold.is_some() || radius;
    PersistentClassArtifact::check_source_size(n, 0, stored, limits)?;
    let graph = persistent_source(input, stored, limits)?;
    if radius {
        params
            .threshold
            .get_or_insert_with(|| graph.enclosing_radius());
    }
    Ok(graph)
}

fn persistent_source(
    (source, data, n, count): GraphInput<'_>,
    stored: bool,
    limits: CertificateLimits,
) -> holos_tda::Result<SparseDistanceMatrix> {
    match source {
        "sparse" => {
            // Only collect the rows if repeats can decide whether the source fits.
            if PersistentClassArtifact::check_source_size(n, count, stored, limits).is_ok() {
                return sparse_graph(n, data, count);
            }
            let rows = decode_triplets(data, count)?.collect();
            PersistentClassArtifact::sparse_source(n, rows, stored, limits)
        }
        "square" => square_graph(data, n, stored, limits),
        "points" => PersistentClassArtifact::point_source(
            &decode_points(data, n, count)?,
            count,
            1,
            stored,
            limits,
        ),
        "condensed" => PersistentClassArtifact::distance_source(
            &decode_condensed(data, count)?,
            stored,
            limits,
        ),
        _ => Err(holos_tda::Error::InvalidInput(format!(
            "unknown persistent graph representation {source:?}"
        ))),
    }
}

fn square_graph(
    distances: &[u8],
    size: usize,
    has_threshold: bool,
    limits: CertificateLimits,
) -> holos_tda::Result<SparseDistanceMatrix> {
    let at = square_view(distances, size)?;
    let count = validate_square_distances(size, at)?;
    PersistentClassArtifact::check_source_size(size, count, has_threshold, limits)?;
    let edges = (0..size).flat_map(|u| {
        (u + 1..size).filter_map(move |v| {
            let d = at(u, v);
            d.is_finite().then_some((u, v, d))
        })
    });
    SparseDistanceMatrix::from_triplet_iter(size, edges)
}

fn validate_square_distances(
    size: usize,
    at: impl Fn(usize, usize) -> f64,
) -> holos_tda::Result<usize> {
    for row in 0..size {
        for column in 0..size {
            let distance = at(row, column);
            if distance.is_nan() || distance < 0.0 {
                return Err(holos_tda::Error::InvalidDistance(format!(
                    "distance at ({row}, {column}) must be non-negative and not NaN, got {distance}"
                )));
            }
        }
        if at(row, row) != 0.0 {
            return Err(holos_tda::Error::InvalidDistance(format!(
                "distance matrix diagonal at ({row}, {row}) must be zero"
            )));
        }
    }
    let mut edges = 0;
    for row in 0..size {
        for column in row + 1..size {
            edges += usize::from(at(row, column).is_finite());
            if at(row, column) != at(column, row) {
                return Err(holos_tda::Error::InvalidInput(format!(
                    "distance matrix is not symmetric at ({row}, {column})"
                )));
            }
        }
    }
    Ok(edges)
}
