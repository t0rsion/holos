#![forbid(unsafe_code)]
#![warn(missing_docs)]

//! Python bindings for holos-tda.

mod batch;
mod bipersistence;
mod circular;
mod common;
mod edge_pairs;
mod persistence;
mod persistent;
mod proof;
mod registration;
mod sensitivity;
mod topology;

use pyo3::prelude::*;

#[pymodule]
fn _core(module: &Bound<'_, PyModule>) -> PyResult<()> {
    registration::register(module)
}
