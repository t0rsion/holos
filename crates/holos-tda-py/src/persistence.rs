//! Single-parameter persistence bindings.

use pyo3::prelude::*;
use pyo3::types::PyByteArray;

use super::common::*;

use holos_tda::{HomologyCycle, rips_cycles_with_classes, rips_cycles_with_classes_sparse};

type Terms = Vec<(usize, usize, u32)>;
type Output = (Bars, Vec<ScalarClassRecord>, Vec<Terms>);

#[pyfunction]
pub(crate) fn euclidean_row(
    py: Python<'_>,
    points: &[u8],
    n: usize,
    d: usize,
    index: usize,
) -> PyResult<Vec<u8>> {
    py.detach(|| {
        let flat = decode_points(points, n, d).map_err(to_err)?;
        let row = DistanceMatrix::euclidean_row(&flat, d, index).map_err(to_err)?;
        Ok(row.into_iter().flat_map(f64::to_ne_bytes).collect())
    })
}

#[pyfunction]
#[pyo3(signature = (points, n, d, max_dim, threshold, modulus, threads, classes, cycles))]
#[allow(clippy::too_many_arguments)]
pub(crate) fn ripser_points<'py>(
    py: Python<'py>,
    points: &[u8],
    n: usize,
    d: usize,
    max_dim: usize,
    threshold: Option<f64>,
    modulus: u32,
    threads: usize,
    classes: bool,
    cycles: bool,
) -> PyResult<(Output, usize, Bound<'py, PyByteArray>)> {
    let size = n
        .checked_mul(n)
        .and_then(|len| len.checked_mul(8))
        .filter(|&bytes| bytes <= isize::MAX as usize)
        .ok_or_else(|| {
            pyo3::exceptions::PyOverflowError::new_err("distance matrix is too large")
        })?;
    let (result, dist, cutoff) = py.detach(|| -> PyResult<_> {
        let dist = point_distances(points, n, d).map_err(to_err)?;
        let cutoff = threshold.unwrap_or_else(|| dist.enclosing_radius());
        let params = params(max_dim, Some(cutoff), modulus, threads, "off", false)?;
        let result = Input::Dense(&dist)
            .solve(&params, classes, cycles)
            .map_err(to_err)?;
        Ok((result, dist, cutoff.min(f64::MAX)))
    })?;
    // Release reduction scratch before allocating the full matrix for Python.
    let mut count = 0;
    let matrix = PyByteArray::new_with(py, size, |buf| {
        count = py.detach(|| export_distances(&dist, buf, cutoff));
        Ok(())
    })?;
    Ok((result, count, matrix))
}

fn export_distances(dist: &DistanceMatrix, buf: &mut [u8], cutoff: f64) -> usize {
    let n = dist.len();
    let pairs = (0..n).flat_map(|i| (0..n).map(move |j| (i, j)));
    let mut count = 0;
    for (dst, (i, j)) in buf.chunks_exact_mut(8).zip(pairs) {
        let w = dist.get(i, j);
        count += usize::from(j < i && w <= cutoff);
        dst.copy_from_slice(&w.to_ne_bytes());
    }
    count
}

enum Input<'a> {
    Dense(&'a DistanceMatrix),
    Sparse(&'a SparseDistanceMatrix),
}

impl Input<'_> {
    fn solve(self, params: &RipsParams, classes: bool, cycles: bool) -> holos_tda::Result<Output> {
        use Input::{Dense, Sparse};
        match (self, classes, cycles) {
            (Dense(d), false, false) => rips_persistence(d, params).map(bars_only),
            (Sparse(d), false, false) => rips_persistence_sparse(d, params).map(bars_only),
            (Dense(d), false, true) => rips_cycles(d, params).map(with_cycles),
            (Sparse(d), false, true) => rips_cycles_sparse(d, params).map(with_cycles),
            (Dense(d), true, false) => rips_persistence_with_classes(d, params)
                .and_then(|result| with_classes(result, Vec::new())),
            (Sparse(d), true, false) => rips_persistence_with_classes_sparse(d, params)
                .and_then(|result| with_classes(result, Vec::new())),
            (Dense(d), true, true) => rips_cycles_with_classes(d, params)
                .and_then(|(result, cycles)| with_classes(result, cycles)),
            (Sparse(d), true, true) => rips_cycles_with_classes_sparse(d, params)
                .and_then(|(result, cycles)| with_classes(result, cycles)),
        }
    }
}

fn bars_only(diagram: holos_tda::Diagram) -> Output {
    (to_bars(diagram), Vec::new(), Vec::new())
}

fn with_cycles(result: CycleDiagram) -> Output {
    (
        to_bars(result.diagram),
        Vec::new(),
        cycle_terms(result.cycles),
    )
}

fn with_classes(result: ExplainedDiagram, cycles: Vec<HomologyCycle>) -> holos_tda::Result<Output> {
    let (bars, classes) = to_explained(result)?;
    Ok((bars, classes, cycle_terms(cycles)))
}

fn cycle_terms(cycles: Vec<HomologyCycle>) -> Vec<Terms> {
    cycles
        .into_iter()
        .map(|cycle| {
            cycle
                .terms
                .into_iter()
                .map(|term| (term.u, term.v, term.coefficient))
                .collect()
        })
        .collect()
}

#[pyfunction]
#[pyo3(signature = (points, n, d, max_dim=1, threshold=None, modulus=2, threads=1, factorization="off", collapse_edges=false, classes=false, cycles=false))]
#[allow(clippy::too_many_arguments)]
pub(crate) fn rips_points(
    py: Python<'_>,
    points: &[u8],
    n: usize,
    d: usize,
    max_dim: usize,
    threshold: Option<f64>,
    modulus: u32,
    threads: usize,
    factorization: &str,
    collapse_edges: bool,
    classes: bool,
    cycles: bool,
) -> PyResult<Output> {
    py.detach(|| {
        let flat = decode_points(points, n, d).map_err(to_err)?;
        let params = params(
            max_dim,
            threshold,
            modulus,
            threads,
            factorization,
            collapse_edges,
        )?;
        if !classes && !cycles {
            return holos_tda::rips_persistence_flat_points(&flat, d, &params)
                .map(bars_only)
                .map_err(to_err);
        }
        match threshold {
            Some(threshold) => {
                let graph = PointCloudGraph::build_flat(
                    &flat,
                    d,
                    PointCloudParams::new(threshold).with_threads(threads),
                )
                .map_err(to_err)?;
                Input::Sparse(graph.matrix())
                    .solve(&params, classes, cycles)
                    .map_err(to_err)
            }
            None => {
                let dist = DistanceMatrix::from_flat_points(&flat, d).map_err(to_err)?;
                Input::Dense(&dist)
                    .solve(&params, classes, cycles)
                    .map_err(to_err)
            }
        }
    })
}

#[pyfunction]
#[pyo3(signature = (data, len, max_dim=1, threshold=None, modulus=2, threads=1, factorization="off", collapse_edges=false, classes=false, cycles=false))]
#[allow(clippy::too_many_arguments)]
pub(crate) fn rips_condensed(
    py: Python<'_>,
    data: &[u8],
    len: usize,
    max_dim: usize,
    threshold: Option<f64>,
    modulus: u32,
    threads: usize,
    factorization: &str,
    collapse_edges: bool,
    classes: bool,
    cycles: bool,
) -> PyResult<Output> {
    py.detach(|| {
        let dist = decode_condensed(data, len).map_err(to_err)?;
        let params = params(
            max_dim,
            threshold,
            modulus,
            threads,
            factorization,
            collapse_edges,
        )?;
        Input::Dense(&dist)
            .solve(&params, classes, cycles)
            .map_err(to_err)
    })
}

// Build the graph in a separate call so Python can release the packed
// triplets before reduction allocates its scratch space.
#[pyclass(frozen, module = "holos_tda._core")]
pub(crate) struct SparseGraph(SparseDistanceMatrix);

#[pymethods]
impl SparseGraph {
    #[new]
    fn new(py: Python<'_>, n: usize, triplets: &[u8], num_triplets: usize) -> PyResult<Self> {
        py.detach(|| {
            sparse_graph(n, triplets, num_triplets)
                .map(Self)
                .map_err(to_err)
        })
    }

    #[pyo3(signature = (threshold=None))]
    fn num_edges(&self, py: Python<'_>, threshold: Option<f64>) -> usize {
        match threshold {
            Some(limit) => py.detach(|| self.0.edges().filter(|&(_, _, d)| d <= limit).count()),
            None => self.0.num_edges(),
        }
    }

    #[allow(clippy::too_many_arguments)]
    #[pyo3(signature = (max_dim=1, threshold=None, modulus=2, threads=1, factorization="off", collapse_edges=false, classes=false, cycles=false))]
    fn solve(
        &self,
        py: Python<'_>,
        max_dim: usize,
        threshold: Option<f64>,
        modulus: u32,
        threads: usize,
        factorization: &str,
        collapse_edges: bool,
        classes: bool,
        cycles: bool,
    ) -> PyResult<Output> {
        py.detach(|| {
            let params = params(
                max_dim,
                threshold,
                modulus,
                threads,
                factorization,
                collapse_edges,
            )?;
            Input::Sparse(&self.0)
                .solve(&params, classes, cycles)
                .map_err(to_err)
        })
    }
}

#[pyfunction]
#[pyo3(signature = (max_dim=1, modulus=2))]
pub(crate) fn max_vertices(max_dim: usize, modulus: u32) -> PyResult<usize> {
    holos_tda::max_vertices(max_dim, modulus).map_err(to_err)
}
