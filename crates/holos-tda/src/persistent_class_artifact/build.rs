use crate::certificate::{CertificateError, CertificateLimits, build_cycle_witness};
use crate::distances::Distances;
use crate::field::is_prime;
use crate::{
    CriticalPair, Diagram, ExplainedDiagram, PersistentClass, RipsParams, SparseDistanceMatrix,
    rips_persistence_with_classes_sparse,
};

use super::model::{PersistenceCycleTerm, PersistenceTriangleTerm, PersistentClassArtifact};

impl PersistentClassArtifact {
    /// Check the H1 proof parameters before constructing a graph.
    ///
    /// The threshold may be positive infinity. Zero must have a positive sign.
    /// Use [`Self::check_source_size`] to check the graph counts separately.
    pub fn check_parameters(
        params: &RipsParams,
        limits: CertificateLimits,
    ) -> Result<(), CertificateError> {
        if params.max_dim < 1 {
            return Err(certificate_error(
                "persistent H1 classes require max_dim of at least 1",
            ));
        }
        if params.collapse_edges {
            return Err(certificate_error(
                "persistent class artifacts do not accept edge collapse",
            ));
        }
        if limits.max_dimension < 1 {
            return Err(certificate_error(
                "persistent H1 artifacts require a dimension limit of at least 1",
            ));
        }
        if limits.max_bars == 0 {
            return Err(certificate_error("persistent class bar exceeds its limit"));
        }
        if limits.max_terms < 2 {
            return Err(certificate_error(
                "persistent class cycle and cocycle exceed the term limit",
            ));
        }
        validate_modulus(params.modulus)?;
        validate_threshold(params.threshold)
    }

    /// Build an artifact for one H1 class-space and basis position.
    ///
    /// `space_index` addresses the interval-ordered class spaces returned by
    /// the native class producer. `basis_index` addresses that space's
    /// canonical basis. The class producer always runs its H1 profile with
    /// `max_dim` set to one. Edge collapse is rejected because the artifact
    /// binds the complete supplied weighted graph.
    pub fn build(
        input: &SparseDistanceMatrix,
        params: &RipsParams,
        space_index: usize,
        basis_index: usize,
        limits: CertificateLimits,
    ) -> Result<Self, CertificateError> {
        preflight(input, params, limits)?;
        let ExplainedDiagram { diagram, spaces } = class_profile(input, params)?;
        let space_count = spaces.len();
        let space = spaces.into_iter().nth(space_index).ok_or_else(|| {
            certificate_error(format!(
                "persistent class space {space_index} is out of range. {}",
                selection_hint(space_count),
            ))
        })?;
        let basis_count = space.basis.len();
        let class = space.basis.into_iter().nth(basis_index).ok_or_else(|| {
            certificate_error(format!(
                "basis index {basis_index} is out of range for space {space_index}. {}",
                selection_hint(basis_count),
            ))
        })?;
        check_pair_count(&space.critical_pairs, basis_count)?;
        class
            .validate_provenance(input)
            .map_err(|error| certificate_error(error.to_string()))?;
        Self::build_witness(
            input,
            params,
            &diagram,
            &space.critical_pairs,
            class,
            limits,
        )
    }

    /// Build an artifact for a canonical H1 class from a scalar Rips computation.
    ///
    /// The record must use `params.modulus` and have valid provenance on the
    /// active graph at its representative scale. The H1 reduction from
    /// [`Self::build`] must reproduce the exact record at `group_id` and
    /// `basis_index`. The artifact binds every edge in `input`, including
    /// edges above the threshold. For a dense record produced at the default
    /// cutoff, set `params.threshold` to the enclosing radius. With `None`,
    /// replay uses every listed edge.
    ///
    /// When a dense producer clips the graph at the threshold, an essential
    /// record uses the last retained edge weight.
    /// Replay uses that weight only if it gives the same active graph.
    pub fn build_for_class(
        input: &SparseDistanceMatrix,
        params: &RipsParams,
        record: &PersistentClass,
        limits: CertificateLimits,
    ) -> Result<Self, CertificateError> {
        Self::build_selected(input, params, record, None, limits)
    }

    pub(crate) fn build_selected(
        input: &SparseDistanceMatrix,
        params: &RipsParams,
        record: &PersistentClass,
        space_index: Option<usize>,
        limits: CertificateLimits,
    ) -> Result<Self, CertificateError> {
        preflight(input, params, limits)?;
        if record.cocycle.modulus != params.modulus {
            return Err(certificate_error(format!(
                "selected class uses modulus {}, but the requested modulus is {}",
                record.cocycle.modulus, params.modulus
            )));
        }
        record
            .validate_provenance(input)
            .map_err(|error| certificate_error(error.to_string()))?;
        let mut replay = params.clone();
        replay.threshold = replay_threshold(input, params.threshold, record);
        let ExplainedDiagram { diagram, spaces } = class_profile(input, &replay)?;
        let space = match space_index {
            Some(index) => spaces
                .into_iter()
                .nth(index)
                .filter(|space| space.id == record.group_id),
            None => spaces.into_iter().find(|space| space.id == record.group_id),
        }
        .ok_or_else(|| {
            certificate_error("persistent class group is absent for this input and threshold")
        })?;
        let basis_count = space.basis.len();
        let class = space
            .basis
            .into_iter()
            .nth(record.basis_index)
            .filter(|class| class == record)
            .ok_or_else(|| certificate_error("record differs from the input's canonical class"))?;
        check_pair_count(&space.critical_pairs, basis_count)?;
        Self::build_witness(
            input,
            &replay,
            &diagram,
            &space.critical_pairs,
            class,
            limits,
        )
    }

    fn build_witness(
        input: &SparseDistanceMatrix,
        params: &RipsParams,
        diagram: &Diagram,
        pairs: &[CriticalPair],
        class: PersistentClass,
        limits: CertificateLimits,
    ) -> Result<Self, CertificateError> {
        let witness = build_cycle_witness(input, params, diagram, pairs, &class.cocycle, limits)?;
        let mut cycle: Vec<_> = witness
            .cycle
            .into_iter()
            .map(|(u, v, coefficient)| PersistenceCycleTerm { u, v, coefficient })
            .collect();
        cycle.sort_unstable();
        let mut bounding_chain: Vec<_> = witness
            .bounding_chain
            .into_iter()
            .map(|(vertices, coefficient)| PersistenceTriangleTerm {
                vertices,
                coefficient,
            })
            .collect();
        bounding_chain.sort_unstable();
        let artifact = Self {
            source: input.clone(),
            threshold: params.threshold,
            class,
            critical_pair: witness.pair,
            cycle,
            bounding_chain,
        };
        super::wire::validate_for_build(&artifact, limits)?;
        Ok(artifact)
    }
}

fn replay_threshold(
    input: &SparseDistanceMatrix,
    threshold: Option<f64>,
    record: &PersistentClass,
) -> Option<f64> {
    let cutoff = threshold?;
    let scale = record.cocycle.scale;
    if !record.interval.is_essential() || cutoff >= input.max_distance() || scale >= cutoff {
        return threshold;
    }
    // Clipping before reduction can move the scale to the last active edge.
    // A different active set must still fail the canonical record comparison.
    let last = input
        .edges()
        .map(|(_, _, d)| d)
        .filter(|&d| d <= cutoff)
        .fold(0.0, f64::max);
    if scale == last { Some(last) } else { threshold }
}

fn class_profile(
    input: &SparseDistanceMatrix,
    params: &RipsParams,
) -> Result<ExplainedDiagram, CertificateError> {
    let mut class_params = params.clone();
    class_params.max_dim = 1;
    let explained = rips_persistence_with_classes_sparse(input, &class_params)
        .map_err(|error| certificate_error(error.to_string()))?;
    if explained.spaces.is_empty() {
        return Err(certificate_error(
            "no H1 class is available for this input, threshold, and modulus",
        ));
    }
    Ok(explained)
}

fn check_pair_count(pairs: &[CriticalPair], basis_count: usize) -> Result<(), CertificateError> {
    if pairs.len() != basis_count {
        return Err(certificate_error(
            "persistent class space has an incomplete critical-pair list",
        ));
    }
    Ok(())
}

fn selection_hint(count: usize) -> String {
    match count {
        0 => "No index is available".into(),
        1 => "The only valid index is 0".into(),
        _ => format!("Choose an index from 0 to {}", count - 1),
    }
}

fn preflight(
    input: &SparseDistanceMatrix,
    params: &RipsParams,
    limits: CertificateLimits,
) -> Result<(), CertificateError> {
    PersistentClassArtifact::check_parameters(params, limits)?;
    PersistentClassArtifact::check_source_size(
        input.len(),
        input.num_edges(),
        params.threshold.is_some(),
        limits,
    )?;
    let threshold = params.threshold.unwrap_or(f64::INFINITY);
    count_triangles(input, threshold, limits.max_triangles)?;
    Ok(())
}

pub(super) fn validate_source_limits(
    vertices: usize,
    edges: usize,
    limits: CertificateLimits,
) -> Result<(), CertificateError> {
    if vertices > limits.max_vertices {
        return Err(certificate_error(format!(
            "{vertices} source vertices exceed the limit {}",
            limits.max_vertices
        )));
    }
    if edges > limits.max_edges {
        return Err(certificate_error(format!(
            "{edges} source edges exceed the limit {}",
            limits.max_edges
        )));
    }
    Ok(())
}

pub(super) fn count_triangles(
    input: &SparseDistanceMatrix,
    threshold: f64,
    maximum: usize,
) -> Result<usize, CertificateError> {
    let edges = input
        .edges()
        .filter(|&(_, _, value)| value <= threshold)
        .map(|(u, v, _)| (u, v));
    let upper = crate::distances::upper_neighbors(input.len(), edges);
    let mut total = 0usize;
    for _ in crate::distances::triangles(&upper) {
        add_triangle(&mut total, maximum)?;
    }
    Ok(total)
}

fn add_triangle(total: &mut usize, maximum: usize) -> Result<(), CertificateError> {
    *total = (*total)
        .checked_add(1)
        .ok_or_else(|| certificate_error("filtered triangle count overflows"))?;
    if *total > maximum {
        return Err(certificate_error(format!(
            "filtered triangle count exceeds the limit {maximum}"
        )));
    }
    Ok(())
}

fn validate_modulus(modulus: u32) -> Result<(), CertificateError> {
    if modulus >= 32_768 || !is_prime(u64::from(modulus)) {
        return Err(certificate_error(format!(
            "modulus must be a prime below 32768, got {modulus}"
        )));
    }
    Ok(())
}

fn validate_threshold(threshold: Option<f64>) -> Result<(), CertificateError> {
    if threshold.is_some_and(|value| {
        value.is_nan() || value < 0.0 || (value == 0.0 && value.to_bits() != 0)
    }) {
        return Err(certificate_error(
            "threshold must be non-negative and not negative zero",
        ));
    }
    Ok(())
}

fn certificate_error(message: impl Into<String>) -> CertificateError {
    CertificateError::new(message)
}
