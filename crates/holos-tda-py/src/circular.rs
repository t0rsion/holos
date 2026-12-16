//! Circular-coordinate bindings.

use pyo3::prelude::*;

use super::common::*;

pub(crate) fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_function(wrap_pyfunction!(circular_from_rows, module)?)?;
    module.add_function(wrap_pyfunction!(circular_from_class, module)?)
}

pub(crate) fn circular_params(tolerance: f64, max_iterations: usize) -> CircularCoordinateParams {
    CircularCoordinateParams::default()
        .with_tolerance(tolerance)
        .with_max_iterations(max_iterations)
}

fn normalized_cocycle(
    graph: &SparseDistanceMatrix,
    terms: CocycleRows,
    modulus: u32,
    scale: f64,
) -> holos_tda::Result<holos_tda::Cocycle> {
    if modulus == 0 {
        return Err(holos_tda::Error::InvalidInput(
            "circular modulus must be positive".into(),
        ));
    }
    cocycle_from_ripser_terms(
        graph,
        modulus,
        scale,
        &terms
            .into_iter()
            .map(|(u, v, coefficient)| (u, v, coefficient.rem_euclid(i64::from(modulus)) as u32))
            .collect::<Vec<_>>(),
    )
}

fn circular_coordinate_record(coordinate: &CircularCoordinate) -> CircularCoordinateRecord {
    (
        coordinate.phase.clone(),
        coordinate.field_multiplier,
        coordinate.divisibility,
        coordinate.energy,
        coordinate.relative_residual,
        coordinate.iterations,
        coordinate
            .class
            .iter()
            .map(|term| (term.basis_index, term.coefficient))
            .collect(),
    )
}

fn circular_result_for_class(
    graph: &SparseDistanceMatrix,
    other: Option<&SparseDistanceMatrix>,
    persistent_class: PersistentClassInput,
    params: CircularCoordinateParams,
    integral: Option<Vec<(usize, usize, i64)>>,
) -> holos_tda::Result<CircularResult> {
    let class = persistent_class_from_input(persistent_class)?;
    class.validate_provenance(graph)?;
    circular_result_from_cocycle(graph, other, class.cocycle, params, integral)
}

fn circular_result_from_cocycle(
    graph: &SparseDistanceMatrix,
    other: Option<&SparseDistanceMatrix>,
    cocycle: holos_tda::Cocycle,
    params: CircularCoordinateParams,
    integral: Option<Vec<(usize, usize, i64)>>,
) -> holos_tda::Result<CircularResult> {
    let integral = integral.map(integral_terms);
    let coordinate = match integral.as_deref() {
        Some(integral) => {
            holos_tda::circular_coordinate_with_integral_lift(graph, &cocycle, integral, params)?
        }
        None => circular_coordinate(graph, &cocycle, params)?,
    };
    let first = circular_coordinate_record(&coordinate);
    if let Some(other) = other {
        continued_result(graph, other, &coordinate, first, params)
    } else {
        single_result(graph, &coordinate, first)
    }
}

pub(crate) fn integral_terms(
    terms: Vec<(usize, usize, i64)>,
) -> Vec<holos_tda::IntegralCocycleTerm> {
    terms
        .into_iter()
        .map(|(u, v, coefficient)| holos_tda::IntegralCocycleTerm { u, v, coefficient })
        .collect()
}

fn reject_modulus_two_continuation(
    modulus: u32,
    has_other: bool,
    has_integral: bool,
) -> holos_tda::Result<()> {
    if modulus == 2 && has_other && has_integral {
        return Err(holos_tda::Error::InvalidInput(
            "modulus 2 continuation is unsupported with a supplied lift; continuation uses automatic lifting on the other graph, which requires an odd prime".into(),
        ));
    }
    Ok(())
}

fn continued_result(
    graph: &SparseDistanceMatrix,
    other: &SparseDistanceMatrix,
    coordinate: &CircularCoordinate,
    first: CircularCoordinateRecord,
    params: CircularCoordinateParams,
) -> holos_tda::Result<CircularResult> {
    let (artifact, continuation) =
        CircularCoordinateArtifact::build_continuation(graph, coordinate, other, params)?;
    let kind = continuation_kind(continuation.topology.kind);
    let continued = continuation
        .coordinate
        .as_ref()
        .map(circular_coordinate_record);
    let artifact = artifact
        .encode()
        .map_err(|error| holos_tda::Error::InvalidInput(error.to_string()))?;
    Ok((
        artifact,
        first,
        kind.into(),
        continuation.topology.ambiguity.len(),
        continued,
    ))
}

fn continuation_kind(kind: CohomologyContinuationKind) -> &'static str {
    match kind {
        CohomologyContinuationKind::Unique => "unique",
        CohomologyContinuationKind::Ambiguous => "ambiguous",
        CohomologyContinuationKind::NoExtension => "no_extension",
        CohomologyContinuationKind::NoNonzeroContinuation => "no_nonzero_continuation",
    }
}

fn single_result(
    graph: &SparseDistanceMatrix,
    coordinate: &CircularCoordinate,
    first: CircularCoordinateRecord,
) -> holos_tda::Result<CircularResult> {
    let artifact = CircularCoordinateArtifact::from_coordinate(graph, coordinate)?
        .encode()
        .map_err(|error| holos_tda::Error::InvalidInput(error.to_string()))?;
    Ok((artifact, first, "single".into(), 0, None))
}

fn circular_graphs(
    source: &str,
    data: (&[u8], usize, usize),
    other: (Option<&[u8]>, usize, usize),
    scale: f64,
    threads: usize,
    modulus: u32,
    has_integral: bool,
) -> holos_tda::Result<(SparseDistanceMatrix, Option<SparseDistanceMatrix>)> {
    let (other, other_n, other_count) = other;
    reject_modulus_two_continuation(modulus, other.is_some(), has_integral)?;
    let graph = circular_graph(source, data, scale, threads)?;
    let other = other
        .map(|bytes| circular_graph(source, (bytes, other_n, other_count), scale, threads))
        .transpose()?;
    Ok((graph, other))
}

fn circular_graph(
    source: &str,
    (data, n, count): (&[u8], usize, usize),
    scale: f64,
    threads: usize,
) -> holos_tda::Result<SparseDistanceMatrix> {
    match source {
        "sparse" => sparse_graph(n, data, count),
        "condensed" => condensed_graph(data, count, scale),
        "points" => {
            let flat = decode_points(data, n, count)?;
            PointCloudGraph::build_flat(
                &flat,
                count,
                PointCloudParams::new(scale).with_threads(threads),
            )
            .map(PointCloudGraph::into_matrix)
        }
        _ => Err(holos_tda::Error::InvalidInput(format!(
            "unknown circular graph representation {source:?}"
        ))),
    }
}

#[pyfunction]
#[pyo3(signature = (source, data, n, count, cocycle, scale, modulus, tolerance, max_iterations, threads, other, other_n, other_count, integral_lift))]
#[allow(clippy::too_many_arguments)]
fn circular_from_rows(
    py: Python<'_>,
    source: &str,
    data: &[u8],
    n: usize,
    count: usize,
    cocycle: CocycleRows,
    scale: f64,
    modulus: u32,
    tolerance: f64,
    max_iterations: usize,
    threads: usize,
    other: Option<&[u8]>,
    other_n: usize,
    other_count: usize,
    integral_lift: Option<Vec<(usize, usize, i64)>>,
) -> PyResult<CircularResult> {
    py.detach(|| {
        let (graph, other) = circular_graphs(
            source,
            (data, n, count),
            (other, other_n, other_count),
            scale,
            threads,
            modulus,
            integral_lift.is_some(),
        )
        .map_err(to_err)?;
        let params = circular_params(tolerance, max_iterations);
        let cocycle = normalized_cocycle(&graph, cocycle, modulus, scale).map_err(to_err)?;
        circular_result_from_cocycle(&graph, other.as_ref(), cocycle, params, integral_lift)
            .map_err(to_err)
    })
}

#[pyfunction]
#[pyo3(signature = (source, data, n, count, persistent_class, tolerance, max_iterations, threads, other, other_n, other_count, integral_lift))]
#[allow(clippy::too_many_arguments)]
fn circular_from_class(
    py: Python<'_>,
    source: &str,
    data: &[u8],
    n: usize,
    count: usize,
    persistent_class: PersistentClassInput,
    tolerance: f64,
    max_iterations: usize,
    threads: usize,
    other: Option<&[u8]>,
    other_n: usize,
    other_count: usize,
    integral_lift: Option<Vec<(usize, usize, i64)>>,
) -> PyResult<CircularResult> {
    py.detach(|| {
        let (graph, other) = circular_graphs(
            source,
            (data, n, count),
            (other, other_n, other_count),
            persistent_class.3,
            threads,
            persistent_class.2,
            integral_lift.is_some(),
        )
        .map_err(to_err)?;
        circular_result_for_class(
            &graph,
            other.as_ref(),
            persistent_class,
            circular_params(tolerance, max_iterations),
            integral_lift,
        )
        .map_err(to_err)
    })
}
