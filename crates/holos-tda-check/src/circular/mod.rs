mod linear;
mod model;
mod verify;
mod wire;

pub(crate) use linear::{
    CheckedPotential, check_integer_triangle_closure, check_reduction, verify_harmonic_claim,
};

pub use model::{
    CircularProofLimits, VerifiedCircularContinuationKind, VerifiedCircularCoordinate,
    VerifiedCircularPhases, VerifiedPhases,
};

use crate::ProofError;
use model::VerifiedCircularBinding;

/// Return true when bytes start with the circular-coordinate magic.
pub fn is_circular_coordinate(bytes: &[u8]) -> bool {
    bytes.starts_with(model::MAGIC)
}

/// Verify a bounded `HOLOSCC` circular-coordinate artifact.
///
/// The checker rebuilds each fixed-scale H1 space. It checks the finite-field
/// class, integer lift, harmonic potential, and optional continuation without
/// linking `holos-tda`.
pub fn verify_circular_coordinate(
    bytes: &[u8],
    limits: CircularProofLimits,
) -> Result<VerifiedCircularCoordinate, ProofError> {
    verify_circular_coordinate_with_phases(bytes, limits).map(|checked| checked.summary)
}

/// Verify a `HOLOSCC` artifact and return the phases for each checked coordinate.
///
/// The checks match [`verify_circular_coordinate`]. If the proof includes
/// a continuation, both states must pass before the checker returns any phases.
pub fn verify_circular_coordinate_with_phases(
    bytes: &[u8],
    limits: CircularProofLimits,
) -> Result<VerifiedCircularPhases, ProofError> {
    limits.validate()?;
    let mut claim = wire::decode_claim(bytes, limits)?;
    let (space, source) = verify::verify_source(&claim, limits)?;
    let mut summary = VerifiedCircularCoordinate {
        modulus: claim.modulus,
        scale: claim.scale,
        tolerance: claim.tolerance,
        states: 1,
        coordinates: 1,
        edges: claim.graph.edges.len(),
        max_relative_residual: source.relative_residual,
        divisibilities: vec![claim.coordinate.divisibility],
        continuation: None,
        ambiguity_rank: 0,
    };
    let mut continued = None;
    if let Some(next) = claim.continuation.take() {
        let checked = verify::verify_continuation(&claim, &space, &next, limits)?;
        summary.states = 2;
        summary.edges += next.graph.edges.len();
        summary.continuation = Some(next.kind);
        summary.ambiguity_rank = next.ambiguity.len();
        if let Some((coordinate, target)) = next.coordinate.zip(checked) {
            summary.coordinates = 2;
            summary.max_relative_residual = source.relative_residual.max(target.relative_residual);
            summary.divisibilities.push(coordinate.divisibility);
            continued = Some(VerifiedPhases {
                potential: coordinate.potential,
                roots: target.roots,
            });
        }
    }
    Ok(VerifiedCircularPhases {
        summary,
        source: VerifiedPhases {
            potential: claim.coordinate.potential,
            roots: source.roots,
        },
        continued,
    })
}

/// Verify one fixed-scale coordinate and expose the fields used by a family.
///
/// `HOLOSCC` version 1 does not encode the producer's harmonic iteration
/// count. Family verification therefore bounds the outer producer parameter,
/// while this binding checks the nested coordinate's mathematical fields.
pub(crate) fn verify_single_binding(
    bytes: &[u8],
    limits: CircularProofLimits,
) -> Result<VerifiedCircularBinding, ProofError> {
    limits.validate()?;
    let claim = wire::decode_claim(bytes, limits)?;
    if claim.continuation.is_some() {
        return Err(ProofError::new(
            "a circular-family entry needs one coordinate state",
        ));
    }
    verify::verify_source(&claim, limits)?;
    Ok(VerifiedCircularBinding {
        vertex_count: claim.graph.vertex_count,
        edges: claim.graph.edges,
        modulus: claim.modulus,
        scale: claim.scale,
        tolerance: claim.tolerance,
        space: claim.coordinate.space,
        class: claim.coordinate.class,
    })
}

#[cfg(test)]
mod tests;
