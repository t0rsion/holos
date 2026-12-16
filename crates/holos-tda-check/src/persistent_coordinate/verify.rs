use std::collections::BTreeMap;

use crate::ProofError;
use crate::circular::{check_integer_triangle_closure, check_reduction, verify_harmonic_claim};
use crate::cohomology::Edge;
use crate::persistent_class::VerifiedPersistentClass;

use super::model::{DecodedPersistentCoordinate, VerifiedPersistentCoordinate};

pub(super) fn verify_decoded(
    claim: DecodedPersistentCoordinate<'_>,
    class: VerifiedPersistentClass,
) -> Result<VerifiedPersistentCoordinate, ProofError> {
    let (modulus, scale) = validate_header(&claim, &class)?;
    let source = source_terms(&class);
    let active = active_edges(&class, scale);
    let integral = checked_integral(&claim, &active)?;
    check_integer_triangle_closure(class.vertex_count(), &active, &integral)?;
    check_reduction(&active, &source, &integral, claim.field_multiplier, modulus)?;
    let checked = verify_harmonic_claim(
        "persistent-coordinate",
        &active,
        &integral,
        claim.divisibility,
        &claim.potential,
        claim.tolerance,
    )?;
    Ok(claim.into_verified(class, active.len(), checked))
}

fn validate_header(
    claim: &DecodedPersistentCoordinate<'_>,
    class: &VerifiedPersistentClass,
) -> Result<(u32, f64), ProofError> {
    let modulus = class.modulus();
    if claim.field_multiplier == 0 || claim.field_multiplier >= modulus {
        return Err(ProofError::new(
            "persistent-coordinate lift multiplier is invalid",
        ));
    }
    if claim.potential.len() != class.vertex_count() {
        return Err(ProofError::new(
            "persistent-coordinate potential count differs from the checked class",
        ));
    }
    Ok((modulus, class.scale()))
}

fn source_terms(class: &VerifiedPersistentClass) -> Vec<(Edge, u32)> {
    class
        .cocycle()
        .iter()
        .map(|term| {
            (
                Edge {
                    u: term.u(),
                    v: term.v(),
                },
                term.coefficient(),
            )
        })
        .collect()
}

fn active_edges(class: &VerifiedPersistentClass, scale: f64) -> Vec<Edge> {
    class
        .source()
        .iter()
        .filter(|edge| edge.value() <= scale)
        .map(|edge| Edge {
            u: edge.u(),
            v: edge.v(),
        })
        .collect()
}

fn checked_integral(
    claim: &DecodedPersistentCoordinate<'_>,
    active: &[Edge],
) -> Result<BTreeMap<Edge, i64>, ProofError> {
    if claim
        .integral
        .iter()
        .any(|(edge, _)| active.binary_search(edge).is_err())
    {
        return Err(ProofError::new(
            "persistent-coordinate integral lift uses an inactive edge",
        ));
    }
    Ok(claim.integral.iter().copied().collect())
}
