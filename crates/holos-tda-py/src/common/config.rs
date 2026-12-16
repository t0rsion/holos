//! Shared persistence parameter parsing.

use pyo3::exceptions::PyValueError;
use pyo3::prelude::{PyErr, PyResult};

use super::core::*;

// Keyword arguments match the Python signature.
pub(crate) fn params(
    max_dim: usize,
    threshold: Option<f64>,
    modulus: u32,
    threads: usize,
    factorization: &str,
    collapse_edges: bool,
) -> PyResult<RipsParams> {
    let mut p = RipsParams::new(max_dim).with_modulus(modulus);
    p.threshold = threshold;
    p.threads = threads.max(1);
    p.factorization = parse_factorization(factorization)?;
    p.collapse_edges = collapse_edges;
    Ok(p)
}

pub(crate) fn parse_factorization(value: &str) -> PyResult<GraphFactorization> {
    match value {
        "auto" => Ok(GraphFactorization::Auto),
        "off" => Ok(GraphFactorization::Off),
        "force" => Ok(GraphFactorization::Force),
        value => Err(PyValueError::new_err(format!(
            "factorization must be auto, off, or force, not {value}"
        ))),
    }
}

pub(crate) fn to_err(e: holos_tda::Error) -> PyErr {
    PyValueError::new_err(e.to_string())
}

pub(crate) fn display_err(error: impl std::fmt::Display) -> PyErr {
    PyValueError::new_err(error.to_string())
}
