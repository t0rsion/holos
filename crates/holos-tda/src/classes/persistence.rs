use rustc_hash::{FxHashMap, FxHashSet};

use crate::collapse::{CollapsedRips, verify::verify_sparse};
use crate::distances::Distances;
use crate::reduce::{H1Capture, RawH1Class};
use crate::{Diagram, Error, Result, RipsParams, SparseDistanceMatrix};

use super::canonical::{
    bar_bits_equal, canonical_edge, canonical_spaces, normalize_map, recanonicalize_space,
};
use super::model::{CriticalSimplex, ExplainedDiagram, PersistentClass};
use super::validation::{oriented_coefficient, validate_h1_cocycle};

/// Compute a diagram and stable H1 classes from a sparse matrix.
///
/// On a fixed graph, class production uses a fixed whole-graph reduction
/// profile. Class identifiers are independent of worker count, structural
/// routing, and optional reduction shortcuts.
pub fn rips_persistence_with_classes_sparse(
    matrix: &SparseDistanceMatrix,
    params: &RipsParams,
) -> Result<ExplainedDiagram> {
    check_class_params(params)?;
    if params.collapse_edges {
        return crate::scalar::collapse_and_explain(matrix, params, |_| Ok(()));
    }
    let (diagram, raw) = capture_classes(matrix, params)?;
    explained_diagram(matrix, params.modulus, diagram, raw)
}

pub(crate) fn classes_before_lift(
    collapsed: &CollapsedRips,
    params: &RipsParams,
    source_max: f64,
) -> Result<ExplainedDiagram> {
    check_class_params(params)?;
    let matrix = &collapsed.matrix;
    let (diagram, mut raw) = capture_classes(matrix, params)?;
    // Sparse inputs retain edges above the threshold. Dense class runs
    // clip first, so their last edge may be in the removal trace.
    let scale = if source_max.is_finite() {
        source_max.min(collapsed.certificate.terminal_level())
    } else {
        collapsed
            .certificate
            .steps()
            .iter()
            .map(|step| step.value())
            .fold(matrix.max_distance(), f64::max)
    };
    for class in &mut raw {
        if class.bar.is_essential() {
            class.scale = scale;
        }
    }
    explained_diagram(matrix, params.modulus, diagram, raw)
}

fn capture_classes(
    matrix: &SparseDistanceMatrix,
    params: &RipsParams,
) -> Result<(Diagram, Vec<RawH1Class>)> {
    let mut raw = Vec::new();
    let capture = H1Capture {
        classes: Some(&mut raw),
        keep_pairs: false,
    };
    let (diagram, _) = crate::solver::capture_h1(matrix, params, capture)?;
    Ok((diagram, raw))
}

fn check_class_params(params: &RipsParams) -> Result<()> {
    if params.max_dim < 1 {
        return Err(Error::InvalidInput(
            "H1 classes require max_dim of at least 1".into(),
        ));
    }
    Ok(())
}

pub(crate) fn explained_diagram(
    matrix: &SparseDistanceMatrix,
    modulus: u32,
    diagram: Diagram,
    raw: Vec<RawH1Class>,
) -> Result<ExplainedDiagram> {
    let spaces = canonical_spaces(matrix, modulus, raw)?;
    let h1 = diagram.in_dim(1).count();
    let explained = ExplainedDiagram { diagram, spaces };
    let class_count = explained.class_count();
    if h1 != class_count {
        return Err(Error::InvalidInput(format!(
            "H1 reduction returned {h1} intervals but {class_count} basis classes"
        )));
    }
    Ok(explained)
}

/// Lift stable H1 cocycles through a checked collapse trace.
///
/// Each distinct H1 interval must have one space in diagram order.
/// The basis classes must match their space and carry provenance for
/// `collapsed.matrix` at their cocycle scale. The returned classes use
/// the reconstructed input vertex labels and edges. The collapse certificate
/// and every lifted cocycle are checked on the original graph.
///
/// The lift keeps the supplied critical pairs. Each simplex must occur
/// only once and have the corresponding interval endpoint as its value
/// in `collapsed.matrix`. The lift does not replay the reduction to verify
/// the pairing.
pub fn lift_h1_classes(
    collapsed: &CollapsedRips,
    mut explained: ExplainedDiagram,
) -> Result<ExplainedDiagram> {
    let original = reconstruct_input(collapsed)?;
    verify_sparse(
        &original,
        collapsed.certificate.requested_threshold(),
        collapsed,
    )
    .map_err(|error| Error::InvalidInput(format!("collapse lift: {error}")))?;
    validate_lift_input(&collapsed.matrix, &explained)?;
    for space in &mut explained.spaces {
        for class in &mut space.basis {
            lift_one(collapsed, class)?;
            validate_h1_cocycle(&original, &class.cocycle)?;
        }
        recanonicalize_space(&original, space)?;
    }
    Ok(explained)
}

fn validate_lift_input(matrix: &SparseDistanceMatrix, explained: &ExplainedDiagram) -> Result<()> {
    let mut modulus = None;
    for space in &explained.spaces {
        let Some(first) = space.basis.first() else {
            return Err(Error::InvalidInput("class space has no basis".into()));
        };
        space.validate_classes(matrix, *modulus.get_or_insert(first.cocycle.modulus))?;
    }
    if explained.classes().any(|class| class.provenance.is_none()) {
        return Err(Error::InvalidInput(
            "persistent class has no interval-bound provenance".into(),
        ));
    }
    if !explained.spaces.is_sorted_by(|a, b| {
        (a.interval.birth, a.interval.death) < (b.interval.birth, b.interval.death)
    }) {
        return Err(Error::InvalidInput(
            "collapse lift: class space intervals must increase strictly".into(),
        ));
    }
    let mut bars = explained.diagram.in_dim(1);
    let matches = explained.classes().all(|class| {
        bars.next()
            .is_some_and(|&bar| bar_bits_equal(bar, class.interval))
    }) && bars.next().is_none();
    if !matches {
        return Err(Error::InvalidInput(
            "collapse lift: classes do not match the H1 bars".into(),
        ));
    }
    check_critical_pairs(matrix, explained)
}

fn check_critical_pairs(matrix: &SparseDistanceMatrix, explained: &ExplainedDiagram) -> Result<()> {
    let mut seen = FxHashSet::default();
    for space in &explained.spaces {
        let interval = space.interval;
        for pair in &space.critical_pairs {
            check_critical_simplex(matrix, &pair.birth, 2, interval.birth, &mut seen)?;
            if pair.death.is_some() != interval.death.is_finite() {
                return Err(Error::InvalidInput(
                    "collapse lift: a death triangle is required exactly for finite H1 bars".into(),
                ));
            }
            if let Some(death) = &pair.death {
                check_critical_simplex(matrix, death, 3, interval.death, &mut seen)?;
            }
        }
    }
    Ok(())
}

fn check_critical_simplex<'a>(
    matrix: &SparseDistanceMatrix,
    simplex: &'a CriticalSimplex,
    size: usize,
    value: f64,
    seen: &mut FxHashSet<&'a [usize]>,
) -> Result<()> {
    let vertices = simplex.vertices.as_slice();
    if vertices.len() != size
        || !vertices.is_sorted_by(|a, b| a < b)
        || vertices.iter().any(|&v| v >= matrix.len())
    {
        return Err(Error::InvalidInput(
            "collapse lift: invalid critical simplex vertices".into(),
        ));
    }
    if !seen.insert(vertices) {
        return Err(Error::InvalidInput(
            "collapse lift: repeated critical simplex".into(),
        ));
    }
    let mut diameter = 0.0f64;
    for (i, &v) in vertices.iter().enumerate() {
        for &u in &vertices[..i] {
            diameter = diameter.max(matrix.get(u, v));
        }
    }
    if simplex.value.to_bits() != value.to_bits() || diameter != value {
        return Err(Error::InvalidInput(
            "collapse lift: critical simplex value differs from the interval or graph".into(),
        ));
    }
    Ok(())
}

fn reconstruct_input(collapsed: &CollapsedRips) -> Result<SparseDistanceMatrix> {
    let mut triplets: Vec<_> = collapsed.matrix.edges().collect();
    triplets.extend(collapsed.certificate.steps().iter().map(|step| {
        let (u, v) = step.edge();
        (u, v, step.value())
    }));
    SparseDistanceMatrix::from_triplets(collapsed.certificate.vertex_count(), &triplets)
}

fn lift_one(collapsed: &CollapsedRips, class: &mut PersistentClass) -> Result<()> {
    let modulus = class.cocycle.modulus as u64;
    let scale = class.cocycle.scale;
    let mut live: FxHashMap<(usize, usize), f64> = collapsed
        .matrix
        .edges()
        .map(|(u, v, value)| ((u, v), value))
        .collect();
    let mut coefficients: FxHashMap<(usize, usize), u64> = class
        .cocycle
        .terms
        .iter()
        .map(|term| ((term.u, term.v), term.coefficient as u64))
        .collect();

    for step in collapsed.certificate.steps().iter().rev() {
        let (u, v) = step.edge();
        if step.value() <= scale {
            let witness = step
                .witnesses()
                .iter()
                .rev()
                .find(|&&(start, _)| start <= scale)
                .map(|&(_, witness)| witness)
                .ok_or_else(|| {
                    Error::InvalidInput(format!(
                        "collapse lift: edge ({u}, {v}) has no witness at scale {scale}"
                    ))
                })?;
            for (a, b) in [(u, witness), (v, witness)] {
                let edge = canonical_edge(a, b);
                let Some(&value) = live.get(&edge) else {
                    return Err(Error::InvalidInput(format!(
                        "collapse lift: witness edge ({}, {}) is not live",
                        edge.0, edge.1
                    )));
                };
                if value > scale {
                    return Err(Error::InvalidInput(format!(
                        "collapse lift: witness edge ({}, {}) is born after scale {scale}",
                        edge.0, edge.1
                    )));
                }
            }
            let vw = oriented_coefficient(&coefficients, v, witness, modulus);
            let wu = oriented_coefficient(&coefficients, witness, u, modulus);
            let coefficient = (modulus - (vw + wu) % modulus) % modulus;
            if coefficient != 0 {
                coefficients.insert((u, v), coefficient);
            }
        }
        if live.insert((u, v), step.value()).is_some() {
            return Err(Error::InvalidInput(format!(
                "collapse lift: edge ({u}, {v}) is restored twice"
            )));
        }
    }
    class.cocycle.terms = normalize_map(coefficients, modulus)?;
    Ok(())
}

#[cfg(test)]
#[path = "lift_tests.rs"]
mod lift_tests;
