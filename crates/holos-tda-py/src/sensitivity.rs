//! Endpoint sensitivities on weighted graphs.

use pyo3::prelude::*;

use crate::common::{decode_floats, decode_triplets, params, to_err};
use crate::edge_pairs;

type Row = (usize, f64, f64, f64, Option<f64>);

pub(crate) fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_function(wrap_pyfunction!(edge_pairs::point_pairs, module)?)?;
    module.add_function(wrap_pyfunction!(edge_pairs::sparse_pairs, module)?)?;
    module.add_function(wrap_pyfunction!(rips_directional_sparse, module)?)
}

#[allow(clippy::too_many_arguments)]
#[pyfunction]
#[pyo3(signature = (n, triplets, len, velocities, max_dim, threshold, modulus, threads))]
fn rips_directional_sparse(
    py: Python<'_>,
    n: usize,
    triplets: &[u8],
    len: usize,
    velocities: &[u8],
    max_dim: usize,
    threshold: Option<f64>,
    modulus: u32,
    threads: usize,
) -> PyResult<Vec<Row>> {
    let params = params(max_dim, threshold, modulus, threads, "off", false)?;
    py.detach(|| {
        let edges = decode_triplets(triplets, len).map_err(to_err)?;
        let rates = decode_floats(velocities, len, "velocities").map_err(to_err)?;
        let moving: Vec<_> = edges
            .zip(rates)
            .map(|((u, v, w), rate)| (u, v, w, rate))
            .collect();
        let rows = holos_tda::rips_directional_sparse(n, &moving, &params).map_err(to_err)?;
        Ok(rows
            .into_iter()
            .map(|row| {
                let bar = row.bar;
                (
                    bar.dim,
                    bar.birth,
                    bar.death,
                    row.birth_velocity,
                    row.death_velocity,
                )
            })
            .collect())
    })
}
