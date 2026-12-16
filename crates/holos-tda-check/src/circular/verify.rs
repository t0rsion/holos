use std::collections::{BTreeMap, BTreeSet};

use crate::ProofError;
use crate::cohomology::{self, ContinuationKind, Space};

use super::linear::{self, CheckedPotential};
use super::model::{
    CircularProofLimits, Claim, ContinuationClaim, CoordinateClaim, GraphClaim,
    VerifiedCircularContinuationKind,
};

pub(super) fn verify_source(
    claim: &Claim,
    limits: CircularProofLimits,
) -> Result<(Space, CheckedPotential), ProofError> {
    let space = Space::build(
        claim.graph.vertex_count,
        1,
        &claim.graph.edges,
        claim.modulus,
        limits.proof,
    )?;
    let checked = verify_coordinate(&claim.graph, claim, &space, &claim.coordinate)?;
    Ok((space, checked))
}

fn verify_coordinate(
    state: &GraphClaim,
    claim: &Claim,
    space: &Space,
    coordinate: &CoordinateClaim,
) -> Result<CheckedPotential, ProofError> {
    verify_space_identifier(state, claim, space, coordinate)?;
    verify_active_terms(state, coordinate)?;
    verify_source_class(state, claim, space, coordinate)?;
    let integral = coordinate
        .integral
        .iter()
        .copied()
        .collect::<BTreeMap<_, _>>();
    linear::check_integer_triangle_closure(state.vertex_count, &state.edges, &integral)?;
    linear::check_reduction(
        &state.edges,
        &coordinate.source,
        &integral,
        coordinate.field_multiplier,
        claim.modulus,
    )?;
    linear::verify_harmonic_claim(
        "circular",
        &state.edges,
        &integral,
        coordinate.divisibility,
        &coordinate.potential,
        claim.tolerance,
    )
}

fn verify_space_identifier(
    state: &GraphClaim,
    claim: &Claim,
    space: &Space,
    coordinate: &CoordinateClaim,
) -> Result<(), ProofError> {
    if space.id(
        state.vertex_count,
        1,
        claim.scale,
        claim.modulus,
        &state.edges,
    ) != coordinate.space
    {
        return Err(ProofError::new(
            "circular cohomology-space identifier is wrong",
        ));
    }
    Ok(())
}

fn verify_active_terms(state: &GraphClaim, coordinate: &CoordinateClaim) -> Result<(), ProofError> {
    let active = state.edges.iter().copied().collect::<BTreeSet<_>>();
    if coordinate
        .source
        .iter()
        .any(|term| !active.contains(&term.0))
        || coordinate
            .integral
            .iter()
            .any(|term| !active.contains(&term.0))
    {
        return Err(ProofError::new("circular cocycle uses an inactive edge"));
    }
    Ok(())
}

fn verify_source_class(
    state: &GraphClaim,
    claim: &Claim,
    space: &Space,
    coordinate: &CoordinateClaim,
) -> Result<(), ProofError> {
    linear::check_field_triangle_closure(
        state.vertex_count,
        &state.edges,
        &coordinate.source,
        claim.modulus,
    )?;
    let class = space.coordinates_of_edge_cocycle(&coordinate.source, claim.modulus)?;
    if class.is_empty() || class != coordinate.class {
        return Err(ProofError::new(
            "circular source does not represent the declared class",
        ));
    }
    Ok(())
}

pub(super) fn verify_continuation(
    claim: &Claim,
    old: &Space,
    declared: &ContinuationClaim,
    limits: CircularProofLimits,
) -> Result<Option<CheckedPotential>, ProofError> {
    let old_state = &claim.graph;
    let new_state = &declared.graph;
    if old_state.vertex_count != new_state.vertex_count {
        return Err(ProofError::new(
            "circular continuation changes the labeled vertex set",
        ));
    }
    let common_edges = old_state
        .edges
        .iter()
        .copied()
        .filter(|edge| new_state.edges.binary_search(edge).is_ok())
        .collect::<Vec<_>>();
    let common = Space::build(
        old_state.vertex_count,
        1,
        &common_edges,
        claim.modulus,
        limits.proof,
    )?;
    let mut target_limits = limits.proof;
    target_limits.max_triangles -= old.triangle_count;
    let new = Space::build(
        new_state.vertex_count,
        1,
        &new_state.edges,
        claim.modulus,
        target_limits,
    )?;
    let actual =
        cohomology::continuation(old, &new, &common, &claim.coordinate.class, claim.modulus)?;
    let actual_kind = verified_kind(actual.kind);
    if actual_kind != declared.kind
        || actual.target != declared.target
        || actual.ambiguity != declared.ambiguity
    {
        return Err(ProofError::new(
            "circular continuation claim differs from the exact relation",
        ));
    }
    let new_coordinate = declared.coordinate.as_ref();
    if (actual_kind == VerifiedCircularContinuationKind::Unique) != new_coordinate.is_some() {
        return Err(ProofError::new(
            "circular continuation coordinate does not match its status",
        ));
    }
    if new_coordinate.is_some_and(|coordinate| coordinate.class != actual.target) {
        return Err(ProofError::new(
            "continued circular coordinate names the wrong target class",
        ));
    }
    new_coordinate
        .map(|coordinate| verify_coordinate(new_state, claim, &new, coordinate))
        .transpose()
}

fn verified_kind(kind: ContinuationKind) -> VerifiedCircularContinuationKind {
    match kind {
        ContinuationKind::Unique => VerifiedCircularContinuationKind::Unique,
        ContinuationKind::Ambiguous => VerifiedCircularContinuationKind::Ambiguous,
        ContinuationKind::NoExtension => VerifiedCircularContinuationKind::NoExtension,
        ContinuationKind::NoNonzeroContinuation => {
            VerifiedCircularContinuationKind::NoNonzeroContinuation
        }
    }
}
