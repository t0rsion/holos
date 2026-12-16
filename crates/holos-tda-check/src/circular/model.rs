use crate::cohomology::{Edge, MapTerm};
use crate::{ProofError, ProofLimits};

pub(super) const MAGIC: &[u8; 8] = b"HOLOSCC\0";
pub(super) const VERSION: u16 = 1;

/// Limits for an independently checked circular-coordinate artifact.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct CircularProofLimits {
    /// General byte, graph, simplex, and term limits.
    ///
    /// Edge and triangle limits apply to the total across encoded states.
    /// The checker applies the same limits separately to the intersection.
    pub proof: ProofLimits,
    /// Largest accepted relative normal-equation residual tolerance.
    pub max_tolerance: f64,
    /// Largest absolute integer cocycle coefficient.
    ///
    /// The value must be at most `i64::MAX`, because wire coefficients are
    /// signed 64-bit values and the checker evaluates both edge orientations.
    pub max_integral_coefficient: u64,
}

impl Default for CircularProofLimits {
    fn default() -> Self {
        Self {
            proof: ProofLimits::default(),
            max_tolerance: 1e-8,
            max_integral_coefficient: 1u64 << 31,
        }
    }
}

/// Checked classification of a two-state circular continuation.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum VerifiedCircularContinuationKind {
    /// The new restriction map has no kernel and one nonzero class matches.
    Unique,
    /// The new restriction map has a nonzero kernel.
    Ambiguous,
    /// No new class has the selected old restriction.
    NoExtension,
    /// Zero is the only new class with the selected old restriction.
    NoNonzeroContinuation,
}

/// Counts and numerical claims from one checked circular artifact.
#[derive(Debug, Clone, PartialEq)]
pub struct VerifiedCircularCoordinate {
    /// Prime field of the selected fixed-scale classes.
    pub modulus: u32,
    /// Fixed flag-complex scale carried by the class identifiers.
    pub scale: f64,
    /// Artifact residual tolerance, bounded by the checker limits.
    pub tolerance: f64,
    /// Graph states checked.
    pub states: usize,
    /// Harmonic coordinates checked.
    pub coordinates: usize,
    /// Total active edge count.
    pub edges: usize,
    /// Largest relative residual among the checked coordinates.
    pub max_relative_residual: f64,
    /// Integral-class divisibilities in coordinate order.
    pub divisibilities: Vec<u64>,
    /// Two-state continuation classification, when present.
    pub continuation: Option<VerifiedCircularContinuationKind>,
    /// Dimension of the new-side ambiguity direction.
    pub ambiguity_rank: usize,
}

/// The summary and phase data from a checked `HOLOSCC` artifact.
#[derive(Debug, Clone, PartialEq)]
pub struct VerifiedCircularPhases {
    /// Counts and numerical claims across both states when a continuation exists.
    pub summary: VerifiedCircularCoordinate,
    /// Phases on the first graph.
    pub source: VerifiedPhases,
    /// Phases on the second graph, present only for a unique nonzero continuation.
    pub continued: Option<VerifiedPhases>,
}

/// A checked vertex potential and its component origins at one scale.
#[derive(Debug, Clone, PartialEq)]
pub struct VerifiedPhases {
    pub(crate) potential: Vec<f64>,
    pub(crate) roots: Vec<usize>,
}

impl VerifiedPhases {
    /// Return `(root, phase)` pairs in vertex order, including isolated vertices.
    ///
    /// The root is the smallest vertex in the active component. Phases are
    /// in turns in `[0, 1)`. Each component has its own origin.
    pub fn component_phases(&self) -> impl ExactSizeIterator<Item = (usize, f64)> + '_ {
        self.roots
            .iter()
            .copied()
            .zip(self.potential.iter().copied().map(canonical_phase))
    }
}

fn canonical_phase(value: f64) -> f64 {
    let phase = value.rem_euclid(1.0);
    if phase >= 1.0 || phase == 0.0 {
        0.0
    } else {
        phase
    }
}

#[derive(Debug)]
pub(super) struct Claim {
    pub(super) modulus: u32,
    pub(super) scale: f64,
    pub(super) tolerance: f64,
    pub(super) graph: GraphClaim,
    pub(super) coordinate: CoordinateClaim,
    pub(super) continuation: Option<ContinuationClaim>,
}

#[derive(Debug)]
pub(super) struct GraphClaim {
    pub(super) vertex_count: usize,
    pub(super) edges: Vec<Edge>,
}

#[derive(Debug)]
pub(super) struct CoordinateClaim {
    pub(super) space: [u8; 32],
    pub(super) field_multiplier: u32,
    pub(super) divisibility: u64,
    pub(super) source: Vec<(Edge, u32)>,
    pub(super) integral: Vec<(Edge, i64)>,
    pub(super) class: Vec<MapTerm>,
    pub(super) potential: Vec<f64>,
}

#[derive(Debug)]
pub(super) struct ContinuationClaim {
    pub(super) graph: GraphClaim,
    pub(super) coordinate: Option<CoordinateClaim>,
    pub(super) kind: VerifiedCircularContinuationKind,
    pub(super) target: Vec<MapTerm>,
    pub(super) ambiguity: Vec<Vec<MapTerm>>,
}

pub(crate) struct VerifiedCircularBinding {
    pub(crate) vertex_count: usize,
    pub(crate) edges: Vec<Edge>,
    pub(crate) modulus: u32,
    pub(crate) scale: f64,
    pub(crate) tolerance: f64,
    pub(crate) space: [u8; 32],
    pub(crate) class: Vec<MapTerm>,
}

pub(super) struct CoordinateIdentity {
    pub(super) space: [u8; 32],
    pub(super) field_multiplier: u32,
    pub(super) divisibility: u64,
}

pub(super) struct CoordinateCounts {
    pub(super) source_count: usize,
    pub(super) integral_count: usize,
    pub(super) potential_count: usize,
}

impl CircularProofLimits {
    pub(crate) fn validate(self) -> Result<(), ProofError> {
        if !self.max_tolerance.is_finite()
            || self.max_tolerance <= 0.0
            || self.max_integral_coefficient == 0
            || self.max_integral_coefficient > i64::MAX as u64
        {
            return Err(ProofError::new("circular checker limits are invalid"));
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::canonical_phase;

    #[test]
    fn canonical_phase_normalizes_wrap_boundaries() {
        assert_eq!(canonical_phase(-1e-17).to_bits(), 0.0f64.to_bits());
        assert_eq!(canonical_phase(-0.0).to_bits(), 0.0f64.to_bits());
        assert_eq!(canonical_phase(2.25), 0.25);
        assert_eq!(canonical_phase(-0.25), 0.75);
    }
}
