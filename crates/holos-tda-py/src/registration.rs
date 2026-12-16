//! Python module registration.

use pyo3::prelude::*;

use super::{
    batch, bipersistence, circular, persistence, persistent, proof, sensitivity, topology,
};

pub(crate) fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    register_persistence(module)?;
    persistent::register(module)?;
    circular::register(module)?;
    bipersistence::register(module)?;
    register_proof_builders(module)?;
    register_cohomology(module)?;
    module.add_function(wrap_pyfunction!(run_cli, module)?)?;
    register_metadata(module)
}

fn register_persistence(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_function(wrap_pyfunction!(persistence::rips_points, module)?)?;
    module.add_function(wrap_pyfunction!(batch::rips_points_batch, module)?)?;
    module.add_function(wrap_pyfunction!(batch::rips_lifetimes, module)?)?;
    module.add_function(wrap_pyfunction!(persistence::rips_condensed, module)?)?;
    register_inputs(module)?;
    sensitivity::register(module)
}

fn register_inputs(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_class::<persistence::SparseGraph>()?;
    module.add_function(wrap_pyfunction!(persistence::euclidean_row, module)?)?;
    module.add_function(wrap_pyfunction!(persistence::ripser_points, module)?)?;
    module.add_function(wrap_pyfunction!(persistence::max_vertices, module)?)
}

fn register_proof_builders(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_function(wrap_pyfunction!(
        proof::compile_explicit_persistence,
        module
    )?)?;
    Ok(())
}

fn register_cohomology(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_function(wrap_pyfunction!(topology::fixed_cohomology, module)?)?;
    module.add_function(wrap_pyfunction!(topology::relate_fixed_cohomology, module)?)?;
    Ok(())
}

#[pyfunction]
fn run_cli(py: Python<'_>, argv: Vec<String>) -> i32 {
    py.detach(|| holos_tda::cli::run_cli(argv))
}

fn register_metadata(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add("__version__", holos_tda::VERSION)?;
    module.add("GIT_HASH", holos_tda::GIT_HASH)?;
    Ok(())
}
