use crate::{
    BipersistenceModule, CircularCoordinateFamily, CircularCoordinateParams,
    DegreeRipsBifiltration, DegreeRipsParams, Error, Result, SparseDistanceMatrix,
};

use super::BipersistenceArtifactLimits;
use super::build::{circular_family_claim, validate_circular_iteration_limit};
use super::digest::hash_payload;
use super::model::{
    ArtifactCircularEntry, ArtifactCircularStatus, ArtifactEdge, BipersistenceArtifact,
};
use super::wire::encode_payload;

impl BipersistenceArtifact {
    /// Reconstruct the module and compare every stored claim.
    pub fn verify(&self, limits: BipersistenceArtifactLimits) -> Result<()> {
        self.verified_payload(limits, None, drop).map(drop)
    }

    pub(super) fn verified_payload<T>(
        &self,
        limits: BipersistenceArtifactLimits,
        families: Option<&mut Vec<CircularCoordinateFamily>>,
        retain: impl FnOnce(BipersistenceModule) -> T,
    ) -> Result<(Vec<u8>, T)> {
        self.validate_claims(limits)?;
        // Ordinary verification drops the module before allocating the payload.
        let retained = retain(self.replay_claims(limits, families)?);
        let payload = encode_payload(self)?;
        if payload
            .len()
            .checked_add(self.digest.len())
            .is_none_or(|size| size > limits.max_bytes)
        {
            return Err(Error::InvalidInput(
                "bipersistence artifact exceeds its byte limit".into(),
            ));
        }
        if hash_payload(&payload) != self.digest {
            return Err(Error::InvalidInput(
                "bipersistence artifact digest differs from its content".into(),
            ));
        }
        Ok((payload, retained))
    }

    fn replay_claims(
        &self,
        limits: BipersistenceArtifactLimits,
        families: Option<&mut Vec<CircularCoordinateFamily>>,
    ) -> Result<BipersistenceModule> {
        let module = self.replay_module(limits)?;
        self.require_module(&module)?;
        self.verify_rectangle_ranks(&module)?;
        self.verify_region_ranks(&module)?;
        self.verify_class_atlases(&module)?;
        self.verify_circular_families(&module, limits, families)?;
        Ok(module)
    }

    fn validate_claims(&self, limits: BipersistenceArtifactLimits) -> Result<()> {
        validate_sorted_claims(&self.rectangles, limits.max_rectangles, |left, right| {
            (left.rectangle.lower, left.rectangle.upper)
                < (right.rectangle.lower, right.rectangle.upper)
        })?;
        validate_sorted_claims(&self.regions, limits.max_regions, |left, right| {
            left.region < right.region
        })?;
        validate_sorted_claims(
            &self.class_atlases,
            limits.max_class_atlases,
            |left, right| {
                (left.base_grade, &left.base_class) < (right.base_grade, &right.base_class)
            },
        )?;
        validate_sorted_claims(
            &self.circular_families,
            limits.max_circular_families,
            |left, right| {
                (left.base_grade, &left.base_class) < (right.base_grade, &right.base_class)
            },
        )?;
        for family in &self.circular_families {
            validate_circular_iteration_limit(family.max_iterations, limits)?;
            for entry in &family.entries {
                validate_circular_entry_shape(entry)?;
            }
        }
        Ok(())
    }

    fn replay_module(&self, limits: BipersistenceArtifactLimits) -> Result<BipersistenceModule> {
        let graph = self.source_graph(limits)?;
        let degree_rips = DegreeRipsBifiltration::from_graph_on_grid(
            &graph,
            self.scale_bits
                .iter()
                .copied()
                .map(f64::from_bits)
                .collect(),
            self.minimum_degrees.clone(),
            DegreeRipsParams {
                max_homology_dimension: 1,
                threshold: Some(f64::from_bits(self.threshold_bits)),
                limits: limits.bifiltration,
            },
        )?;
        BipersistenceModule::from_degree_rips(&degree_rips, self.modulus, limits.module)
    }

    fn verify_rectangle_ranks(&self, module: &BipersistenceModule) -> Result<()> {
        for claim in &self.rectangles {
            if module.rectangle_rank(claim.rectangle)? != claim.rank {
                return Err(Error::InvalidInput(
                    "a bipersistence rectangle rank differs from exact replay".into(),
                ));
            }
        }
        Ok(())
    }

    fn verify_region_ranks(&self, module: &BipersistenceModule) -> Result<()> {
        for claim in &self.regions {
            if module.region_rank(&claim.region)? != claim.rank {
                return Err(Error::InvalidInput(
                    "a bipersistence region rank differs from exact replay".into(),
                ));
            }
        }
        Ok(())
    }

    fn verify_class_atlases(&self, module: &BipersistenceModule) -> Result<()> {
        for atlas in &self.class_atlases {
            if module.class_atlas(atlas.base_grade, &atlas.base_class)? != *atlas {
                return Err(Error::InvalidInput(
                    "a bipersistence class atlas differs from exact replay".into(),
                ));
            }
        }
        Ok(())
    }

    fn verify_circular_families(
        &self,
        module: &BipersistenceModule,
        limits: BipersistenceArtifactLimits,
        mut families: Option<&mut Vec<CircularCoordinateFamily>>,
    ) -> Result<()> {
        if let Some(out) = &mut families {
            out.reserve_exact(self.circular_families.len());
        }
        for family in &self.circular_families {
            let atlas = self
                .class_atlases
                .iter()
                .find(|atlas| {
                    atlas.base_grade == family.base_grade && atlas.base_class == family.base_class
                })
                .ok_or_else(|| {
                    Error::InvalidInput(
                        "a circular family does not name a stored class atlas".into(),
                    )
                })?;
            let (expected, replayed) = circular_family_claim(
                module,
                atlas,
                CircularCoordinateParams {
                    tolerance: f64::from_bits(family.tolerance_bits),
                    max_iterations: family.max_iterations,
                    cohomology: limits.module.cohomology,
                },
                limits,
            )?;
            if expected != *family {
                return Err(Error::InvalidInput(
                    "a circular family differs from exact replay".into(),
                ));
            }
            if let Some(out) = &mut families {
                out.push(replayed);
            }
        }
        Ok(())
    }

    pub(super) fn source_graph(
        &self,
        limits: BipersistenceArtifactLimits,
    ) -> Result<SparseDistanceMatrix> {
        let (vertices, edges) = self.source();
        if edges.len() > limits.max_source_edges {
            return Err(Error::InvalidInput(
                "bipersistence source edge count exceeds its limit".into(),
            ));
        }
        SparseDistanceMatrix::from_triplets(vertices, &edges.collect::<Vec<_>>())
    }

    pub(super) fn require_module(&self, module: &BipersistenceModule) -> Result<()> {
        let source = module.degree_rips().source();
        let source_edges = source.edges().map(|(u, v, value)| ArtifactEdge {
            u,
            v,
            value_bits: value.to_bits(),
        });
        let scale_bits = module.scales().iter().map(|scale| scale.to_bits());
        if source.len() != self.vertex_count
            || source_edges.ne(self.edges.iter().copied())
            || module.degree_rips().threshold().to_bits() != self.threshold_bits
            || module.modulus() != self.modulus
            || scale_bits.ne(self.scale_bits.iter().copied())
            || module.minimum_degrees() != self.minimum_degrees
            || module.nodes() != self.nodes
            || module.cover_maps() != self.cover_maps
        {
            return Err(Error::InvalidInput(
                "bipersistence module differs from the artifact claim".into(),
            ));
        }
        Ok(())
    }
}

pub(super) fn validate_circular_entry_shape(entry: &ArtifactCircularEntry) -> Result<()> {
    match (entry.extension, &entry.status) {
        (crate::ClassExtensionKind::Unique, ArtifactCircularStatus::NotAttempted) => Err(
            Error::InvalidInput("a unique circular extension has no computation status".into()),
        ),
        (crate::ClassExtensionKind::Unique, ArtifactCircularStatus::Success(bytes))
            if bytes.is_empty() =>
        {
            Err(Error::InvalidInput(
                "a successful circular status has no coordinate".into(),
            ))
        }
        (
            crate::ClassExtensionKind::Ambiguous | crate::ClassExtensionKind::NoExtension,
            ArtifactCircularStatus::NotAttempted,
        ) => Ok(()),
        (crate::ClassExtensionKind::Ambiguous | crate::ClassExtensionKind::NoExtension, _) => Err(
            Error::InvalidInput("a non-unique circular extension has a computation status".into()),
        ),
        (crate::ClassExtensionKind::Unique, _) => Ok(()),
    }
}

fn validate_sorted_claims<T>(
    claims: &[T],
    maximum: usize,
    mut precedes: impl FnMut(&T, &T) -> bool,
) -> Result<()> {
    if claims.len() > maximum || claims.windows(2).any(|pair| !precedes(&pair[0], &pair[1])) {
        return Err(Error::InvalidInput(
            "bipersistence derived claims are not canonical or exceed their limits".into(),
        ));
    }
    Ok(())
}
