mod atlas;
mod claims;
mod grid;
mod linear;
mod module;
mod node;
mod queries;
mod wire;

pub use claims::{BipersistenceProofLimits, VerifiedBipersistence};

use crate::{PersistentSourceEdge, ProofError};
use module::CheckedModule;
use wire::MAGIC;

/// Return true when bytes start with the bipersistence magic.
pub fn is_bipersistence(bytes: &[u8]) -> bool {
    bytes.starts_with(MAGIC)
}

/// Verify a bounded `HOLOSBP` finite bipersistence artifact.
///
/// The checker validates the declared finite degree-Rips grid. It rebuilds
/// every `H¹` space and cover restriction, checks each square, and recomputes
/// rectangle ranks, connected-region ranks, and class-extension atlases. It
/// checks circular-family entries against their extensions and independently
/// verifies successful nested coordinates. For a failed lift or solve, it
/// checks the status shape but does not confirm which computation failed.
pub fn verify_bipersistence(
    bytes: &[u8],
    limits: BipersistenceProofLimits,
) -> Result<VerifiedBipersistence, ProofError> {
    verify_bipersistence_with_source(bytes, limits).map(|(summary, _)| summary)
}

/// Verify a `HOLOSBP` artifact and return its summary and source edges.
///
/// The checks match [`verify_bipersistence`]. The edges follow canonical
/// endpoint order and include any stored weights above the last scale.
/// [`VerifiedBipersistence::vertices`] includes isolated vertices.
pub fn verify_bipersistence_with_source(
    bytes: &[u8],
    limits: BipersistenceProofLimits,
) -> Result<(VerifiedBipersistence, Vec<PersistentSourceEdge>), ProofError> {
    let claim = wire::decode_claim(bytes, limits)?;
    let checked = CheckedModule::build(&claim, limits)?;
    checked.verify_claims(&claim, limits)?;
    let status_counts = circular_family_status_counts(&claim);
    let summary = VerifiedBipersistence {
        vertices: claim.vertex_count,
        edges: claim.edges.len(),
        scales: claim.scale_bits.len(),
        density_levels: claim.minimum_degrees.len(),
        nodes: claim.nodes.len(),
        cover_maps: claim.cover_maps.len(),
        rectangles: claim.rectangles.len(),
        regions: claim.rank_regions.len(),
        class_atlases: claim.class_atlases.len(),
        circular_families: claim.circular_families.len(),
        circular_family_successes: status_counts[0],
        circular_family_lift_failures: status_counts[1],
        circular_family_solve_failures: status_counts[2],
        circular_family_not_attempted: status_counts[3],
        modulus: claim.modulus,
    };
    Ok((summary, claim.edges))
}

fn circular_family_status_counts(claim: &claims::Claim) -> [usize; 4] {
    claim
        .circular_families
        .iter()
        .flat_map(|family| family.entries.iter())
        .fold([0; 4], |mut counts, entry| {
            let position = match &entry.status {
                claims::CircularFamilyStatus::Success(_) => 0,
                claims::CircularFamilyStatus::LiftFailed => 1,
                claims::CircularFamilyStatus::SolveFailed => 2,
                claims::CircularFamilyStatus::NotAttempted => 3,
            };
            counts[position] += 1;
            counts
        })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn probe_is_exact() {
        assert!(is_bipersistence(b"HOLOSBP\0anything"));
        assert!(!is_bipersistence(b"HOLOSBanything"));
    }

    #[test]
    fn truncated_inputs_are_errors() {
        for bytes in [&[][..], &[0u8; 31], &[0u8; 32], b"HOLOSBP\0"] {
            assert!(verify_bipersistence(bytes, BipersistenceProofLimits::default()).is_err());
        }
    }
}
