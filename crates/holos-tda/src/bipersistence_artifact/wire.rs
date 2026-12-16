#[path = "decode.rs"]
mod decode;
#[path = "encode.rs"]
mod encode;

use crate::{BipersistenceModule, CircularCoordinateFamily, CohomologyClassAtlas, Result};

use super::model::BipersistenceArtifact;
use super::{
    BipersistenceArtifactLimits, BipersistenceArtifactSummary, BipersistenceRectangleClaim,
    BipersistenceRegionClaim,
};

pub(super) fn encode_payload(artifact: &BipersistenceArtifact) -> Result<Vec<u8>> {
    encode::encode_payload(artifact)
}

impl BipersistenceArtifact {
    /// Encode canonical `HOLOSBP` version 2 bytes.
    pub fn encode(&self, limits: BipersistenceArtifactLimits) -> Result<Vec<u8>> {
        self.encode_with_families(limits, None)
    }

    pub(crate) fn encode_with_families(
        &self,
        limits: BipersistenceArtifactLimits,
        families: Option<&mut Vec<CircularCoordinateFamily>>,
    ) -> Result<Vec<u8>> {
        let (mut output, ()) = self.verified_payload(limits, families, drop)?;
        output.extend_from_slice(&self.digest);
        Ok(output)
    }

    /// Decode and verify canonical `HOLOSBP` version 2 bytes.
    pub fn decode(bytes: &[u8], limits: BipersistenceArtifactLimits) -> Result<Self> {
        decode::decode_artifact(bytes, limits, None, drop).map(|(artifact, ())| artifact)
    }

    /// Decode the artifact and return the module reconstructed during verification.
    ///
    /// The artifact keeps its stored claims. Queries on the module use
    /// `limits.module`. To add a claim, pass the module to a recording
    /// method such as [`Self::record_region`].
    pub fn decode_with_module(
        bytes: &[u8],
        limits: BipersistenceArtifactLimits,
    ) -> Result<(Self, BipersistenceModule)> {
        decode::decode_artifact(bytes, limits, None, std::convert::identity)
    }

    /// Decode the artifact and return the circular families computed during verification.
    ///
    /// Families follow the order of base grade and base class. Some stored
    /// atlases have no family. [`Self::decode`] discards the coordinates and
    /// solver diagnostics after checking each family.
    pub fn decode_with_families(
        bytes: &[u8],
        limits: BipersistenceArtifactLimits,
    ) -> Result<(Self, Vec<CircularCoordinateFamily>)> {
        let mut families = Vec::new();
        let (artifact, ()) = decode::decode_artifact(bytes, limits, Some(&mut families), drop)?;
        Ok((artifact, families))
    }

    /// Structural counts without replaying the artifact.
    pub fn summary(&self) -> BipersistenceArtifactSummary {
        BipersistenceArtifactSummary {
            vertices: self.vertex_count,
            edges: self.edges.len(),
            nodes: self.nodes.len(),
            cover_maps: self.cover_maps.len(),
            rectangles: self.rectangles.len(),
            regions: self.regions.len(),
            class_atlases: self.class_atlases.len(),
            circular_families: self.circular_families.len(),
        }
    }

    /// Stored generalized rectangle-rank claims.
    pub fn rectangles(&self) -> &[BipersistenceRectangleClaim] {
        &self.rectangles
    }

    /// Stored generalized connected-region rank claims.
    pub fn regions(&self) -> &[BipersistenceRegionClaim] {
        &self.regions
    }

    /// Stored class-extension atlases.
    pub fn class_atlases(&self) -> &[CohomologyClassAtlas] {
        &self.class_atlases
    }
}
