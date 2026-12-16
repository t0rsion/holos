//! Independent replay and source checks for a selected H1 interval.

use holos_tda::CircularCoordinateParams;
use holos_tda_check::{
    CircularProofLimits, ProofLimits, VerifiedPersistentClass, VerifiedPersistentCoordinate,
    is_persistent_coordinate, verify_persistent_class, verify_persistent_coordinate,
};
use pyo3::prelude::*;
use pyo3::types::{PyBytes, PyIterator};

use super::{CycleRecord, PersistentClassArtifact, PersistentCoordinateArtifact, persistent_graph};
use crate::circular::integral_terms;
use crate::common::{
    CertificateLimits, RipsParams, decode_points, decode_triplets, display_err, hex_digest,
};

// PyO3 cannot extract a borrowed str inside a tuple on the Python 3.9 stable ABI.
type PackedSource<'a> = (String, &'a [u8], usize, usize);

pub(super) fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_class::<H1Witness>()?;
    module.add_class::<H1Coordinate>()?;
    module.add_function(wrap_pyfunction!(_build_h1, module)?)?;
    module.add_function(wrap_pyfunction!(_verify_h1, module)?)
}

/// A checked H1 basis class and its cycle, cocycle, and death chain.
///
/// The critical pair belongs to the interval group. It need not
/// identify the basis vector when the interval is repeated.
/// The witness retains the decoded source graph and the artifact bytes.
#[pyclass(frozen, subclass, module = "holos_tda")]
struct H1Witness {
    /// The artifact bytes that passed replay.
    #[pyo3(get)]
    artifact: Py<PyBytes>,
    class: VerifiedPersistentClass,
}

#[pymethods]
impl H1Witness {
    fn __repr__(slf: &Bound<'_, Self>) -> PyResult<String> {
        let name = slf.get_type().name()?;
        let proof = slf.get();
        Ok(format!(
            "{name}(interval={:?}, modulus={}, multiplicity={}, basis_index={})",
            proof.interval(),
            proof.modulus(),
            proof.multiplicity(),
            proof.basis_index()
        ))
    }

    /// The number of source vertices, including isolates.
    #[getter]
    fn vertex_count(&self) -> usize {
        self.class.vertex_count()
    }

    /// The number of finite source edges, including edges above the threshold.
    #[getter]
    fn edge_count(&self) -> usize {
        self.class.source().len()
    }

    /// The cutoff in the artifact, or None for the full graph.
    #[getter]
    fn threshold(&self) -> Option<f64> {
        self.class.threshold()
    }

    /// The prime coefficient modulus.
    #[getter]
    fn modulus(&self) -> u32 {
        self.class.modulus()
    }

    /// The birth and death values of the selected class.
    #[getter]
    fn interval(&self) -> (f64, f64) {
        let bar = self.class.interval();
        (bar.birth, bar.death)
    }

    /// The number of H1 bars with this interval.
    #[getter]
    fn multiplicity(&self) -> usize {
        self.class.interval_multiplicity()
    }

    /// The scale of the checked cocycle.
    #[getter]
    fn scale(&self) -> f64 {
        self.class.scale()
    }

    /// The hexadecimal identifier of the selected basis class.
    #[getter]
    fn class_id(&self) -> String {
        hex_digest(self.class.class_id())
    }

    /// The hexadecimal identifier of the interval group.
    #[getter]
    fn group_id(&self) -> String {
        hex_digest(self.class.group_id())
    }

    /// The zero-based index of this interval in replay order, by birth then death.
    #[getter]
    fn space_index(&self) -> usize {
        self.class.space_index()
    }

    /// The zero-based position in the canonical basis of the interval group.
    #[getter]
    fn basis_index(&self) -> usize {
        self.class.basis_index()
    }

    /// The endpoints of the critical birth edge in ascending order.
    #[getter]
    fn birth_edge(&self) -> (usize, usize) {
        self.class.critical_pair().birth().into()
    }

    /// The vertices of the critical death triangle, or None for an infinite bar.
    #[getter]
    fn death_triangle(&self) -> Option<(usize, usize, usize)> {
        self.class.critical_pair().death().map(Into::into)
    }

    /// The birth cycle as (u, v, coefficient) terms.
    #[getter]
    fn cycle(&self) -> CycleRecord {
        self.class
            .cycle()
            .iter()
            .map(|term| (term.u(), term.v(), term.coefficient()))
            .collect()
    }

    /// The selected cocycle as (u, v, coefficient) terms.
    #[getter]
    fn cocycle(&self) -> CycleRecord {
        self.class
            .cocycle()
            .iter()
            .map(|term| (term.u(), term.v(), term.coefficient()))
            .collect()
    }

    /// The death chain as (u, v, w, coefficient) terms. An infinite bar has no terms.
    #[getter]
    fn bounding_chain(&self) -> Vec<(usize, usize, usize, u32)> {
        self.class
            .bounding_chain()
            .iter()
            .map(|term| {
                let [u, v, w] = term.vertices();
                (u, v, w, term.coefficient())
            })
            .collect()
    }

    /// Compare an oriented edge cochain with this H1 class at one scale.
    ///
    /// Return a field element a if the input minus a times the checked
    /// cocycle is a coboundary. Zero denotes a coboundary and one denotes
    /// the same class. Return None for a nonclosed cochain or a class
    /// outside this span.
    ///
    /// Each (u, v, coefficient) row contains integers. Reversing an edge
    /// negates its coefficient. Repeated rows add modulo the checked prime,
    /// which must match modulus. The endpoints must be distinct source
    /// vertices. Only source edges of weight at most scale contribute.
    /// Missing coefficients are zero.
    ///
    /// The float64 scale must lie between birth and self.scale,
    /// inclusive. The comparison does not check where the rows came from.
    #[pyo3(signature = (terms, *, scale, modulus))]
    fn restricted_cochain_factor<'py>(
        &self,
        py: Python<'py>,
        terms: &Bound<'py, PyAny>,
        scale: &Bound<'py, PyAny>,
        modulus: &Bound<'py, PyAny>,
    ) -> PyResult<Option<u32>> {
        let args = (terms, scale, modulus, self.modulus(), self.vertex_count());
        let (scale, rows) = py
            .import("holos_tda.witness")?
            .call_method1("_cochain_query", args)?
            .extract::<(f64, Bound<'_, PyIterator>)>()?;
        let terms = rows
            .map(|row| row?.extract::<(usize, usize, i64)>())
            .collect::<PyResult<Vec<_>>>()?;
        py.detach(|| {
            self.class
                .restricted_cochain_factor(scale, &terms)
                .map_err(display_err)
        })
    }
}

/// A checked H1 class with a circular coordinate at its representative scale.
#[pyclass(frozen, get_all, extends = H1Witness, module = "holos_tda")]
struct H1Coordinate {
    /// The phase of each vertex in turns. Each component has its own origin.
    phase: Vec<f64>,
    /// The root vertex of each vertex's component at the representative scale.
    component_roots: Vec<usize>,
    /// The nonzero field multiplier used to lift the selected class.
    field_multiplier: u32,
    /// The greatest common divisor of the integer periods.
    divisibility: u64,
    /// The integer lift as (u, v, coefficient) terms.
    integral: Vec<(usize, usize, i64)>,
    /// The relative residual recomputed by the checker.
    relative_residual: f64,
    /// The residual tolerance recorded in the artifact.
    tolerance: f64,
}

impl H1Coordinate {
    fn new(checked: &VerifiedPersistentCoordinate) -> Self {
        let (component_roots, phase) = checked.component_phases().unzip();
        let integral = checked
            .integral()
            .iter()
            .map(|term| (term.u(), term.v(), term.coefficient()))
            .collect();
        Self {
            phase,
            component_roots,
            field_multiplier: checked.field_multiplier(),
            divisibility: checked.divisibility(),
            integral,
            relative_residual: checked.relative_residual(),
            tolerance: checked.tolerance(),
        }
    }
}

#[pyfunction]
#[pyo3(signature = (source, threshold, modulus, selection, coordinate, integral_lift))]
fn _build_h1(
    py: Python<'_>,
    source: PackedSource<'_>,
    threshold: Option<f64>,
    modulus: u32,
    selection: (usize, usize),
    coordinate: bool,
    integral_lift: Option<Vec<(usize, usize, i64)>>,
) -> PyResult<Vec<u8>> {
    py.detach(|| {
        let (kind, data, n, count) = source;
        let mut params = RipsParams::new(1).with_modulus(modulus);
        params.threshold = threshold.map(|value| if value == 0.0 { 0.0 } else { value });
        let limits = CertificateLimits::default();
        let graph = persistent_graph((&kind, data, n, count), &mut params, true, limits)
            .map_err(display_err)?;
        let class =
            PersistentClassArtifact::build(&graph, &params, selection.0, selection.1, limits)
                .map_err(display_err)?;
        if !coordinate {
            return class.encode(limits).map_err(display_err);
        }
        let lift = integral_lift.map(integral_terms);
        let coordinate = PersistentCoordinateArtifact::build(
            &class,
            CircularCoordinateParams::default(),
            lift.as_deref(),
        )
        .map_err(display_err)?;
        drop(class);
        coordinate.encode(limits).map_err(display_err)
    })
}

#[pyfunction]
#[pyo3(signature = (artifact, source=None))]
fn _verify_h1<'py>(
    py: Python<'py>,
    artifact: &Bound<'py, PyBytes>,
    source: Option<PackedSource<'_>>,
) -> PyResult<(Bound<'py, H1Witness>, Option<f64>)> {
    let bytes = artifact.as_bytes();
    let (class, coordinate, radius) = py.detach(move || {
        let (class, coordinate) = if is_persistent_coordinate(bytes) {
            let checked = verify_persistent_coordinate(bytes, CircularProofLimits::default())
                .map_err(display_err)?;
            let coordinate = H1Coordinate::new(&checked);
            (checked.into_class(), Some(coordinate))
        } else {
            let class =
                verify_persistent_class(bytes, ProofLimits::default()).map_err(display_err)?;
            (class, None)
        };
        let radius = match source {
            Some(source) => check_source(&class, source)?,
            None => None,
        };
        Ok::<_, PyErr>((class, coordinate, radius))
    })?;
    let witness = H1Witness {
        artifact: artifact.clone().unbind(),
        class,
    };
    let proof = match coordinate {
        Some(coordinate) => Bound::new(py, (coordinate, witness))?.into_super(),
        None => Bound::new(py, witness)?,
    };
    Ok((proof, radius))
}

fn check_source(
    class: &VerifiedPersistentClass,
    (kind, data, n, count): PackedSource<'_>,
) -> PyResult<Option<f64>> {
    match kind.as_str() {
        "points" => {
            let points = decode_points(data, n, count).map_err(display_err)?;
            class
                .check_point_source(&points, count)
                .map(Some)
                .map_err(display_err)
        }
        "sparse" => {
            let triplets: Vec<_> = decode_triplets(data, count).map_err(display_err)?.collect();
            class
                .check_sparse_source(n, &triplets)
                .map_err(display_err)?;
            Ok(None)
        }
        _ => Err(display_err("expected a point or sparse source")),
    }
}
