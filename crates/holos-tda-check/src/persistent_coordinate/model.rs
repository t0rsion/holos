use crate::ProofBar;
use crate::circular::{CheckedPotential, VerifiedPhases};
use crate::cohomology::Edge;
use crate::persistent_class::VerifiedPersistentClass;

/// A checked harmonic coordinate bound to one persistent H1 class.
#[derive(Debug, Clone, PartialEq)]
pub struct VerifiedPersistentCoordinate {
    class: VerifiedPersistentClass,
    tolerance: f64,
    field_multiplier: u32,
    divisibility: u64,
    active_edges: usize,
    relative_residual: f64,
    integral: Vec<VerifiedIntegralTerm>,
    phases: VerifiedPhases,
    payload_digest: [u8; 32],
}

/// One checked nonzero integer coefficient on an active edge.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct VerifiedIntegralTerm {
    u: usize,
    v: usize,
    coefficient: i64,
}

impl VerifiedIntegralTerm {
    /// Return the lower edge endpoint.
    pub fn u(&self) -> usize {
        self.u
    }

    /// Return the higher edge endpoint.
    pub fn v(&self) -> usize {
        self.v
    }

    /// Return the checked integer coefficient.
    pub fn coefficient(&self) -> i64 {
        self.coefficient
    }
}

impl VerifiedPersistentCoordinate {
    /// Return the checked persistent-class artifact.
    pub fn class(&self) -> &VerifiedPersistentClass {
        &self.class
    }

    /// Consume the coordinate and return its checked H1 class.
    pub fn into_class(self) -> VerifiedPersistentClass {
        self.class
    }

    /// Return the number of labeled vertices in the checked source.
    pub fn vertex_count(&self) -> usize {
        self.class.vertex_count()
    }

    /// Return the number of source edges active at the representative scale.
    pub fn active_edges(&self) -> usize {
        self.active_edges
    }

    /// Return the checked coefficient modulus.
    pub fn modulus(&self) -> u32 {
        self.class.modulus()
    }

    /// Return the checked representative scale.
    pub fn scale(&self) -> f64 {
        self.class.scale()
    }

    /// Return the relative residual bound.
    pub fn tolerance(&self) -> f64 {
        self.tolerance
    }

    /// Return the checked field multiplier.
    pub fn field_multiplier(&self) -> u32 {
        self.field_multiplier
    }

    /// Return the recomputed integral divisibility.
    pub fn divisibility(&self) -> u64 {
        self.divisibility
    }

    /// Return the recomputed relative harmonic residual.
    pub fn relative_residual(&self) -> f64 {
        self.relative_residual
    }

    /// Return the checked integer lift terms.
    pub fn integral(&self) -> &[VerifiedIntegralTerm] {
        &self.integral
    }

    /// Return the checked gauge-fixed vertex potential.
    pub fn potential(&self) -> &[f64] {
        &self.phases.potential
    }

    /// Return the canonical phase derived from the checked potential.
    pub fn phase(&self) -> Vec<f64> {
        self.component_phases().map(|(_, phase)| phase).collect()
    }

    /// Return `(root, phase)` pairs in vertex order at the representative scale.
    ///
    /// See [`VerifiedPhases::component_phases`] for the component origins.
    pub fn component_phases(&self) -> impl ExactSizeIterator<Item = (usize, f64)> + '_ {
        self.phases.component_phases()
    }

    /// Return the checked persistent interval.
    pub fn interval(&self) -> ProofBar {
        self.class.interval()
    }

    /// Return the SHA-256 digest of the outer artifact payload.
    pub fn payload_digest(&self) -> &[u8; 32] {
        &self.payload_digest
    }
}

pub(crate) struct DecodedPersistentCoordinate<'a> {
    pub(crate) nested_bytes: &'a [u8],
    pub(crate) tolerance: f64,
    pub(crate) field_multiplier: u32,
    pub(crate) divisibility: u64,
    pub(crate) integral: Vec<(Edge, i64)>,
    pub(crate) potential: Vec<f64>,
    pub(crate) payload_digest: [u8; 32],
}

impl DecodedPersistentCoordinate<'_> {
    pub(crate) fn into_verified(
        self,
        class: VerifiedPersistentClass,
        active_edges: usize,
        checked: CheckedPotential,
    ) -> VerifiedPersistentCoordinate {
        let integral = self
            .integral
            .into_iter()
            .map(|(edge, coefficient)| VerifiedIntegralTerm {
                u: edge.u,
                v: edge.v,
                coefficient,
            })
            .collect();
        VerifiedPersistentCoordinate {
            class,
            tolerance: self.tolerance,
            field_multiplier: self.field_multiplier,
            divisibility: self.divisibility,
            active_edges,
            relative_residual: checked.relative_residual,
            integral,
            phases: VerifiedPhases {
                potential: self.potential,
                roots: checked.roots,
            },
            payload_digest: self.payload_digest,
        }
    }
}
