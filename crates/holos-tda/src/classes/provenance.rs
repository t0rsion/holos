use sha2::{Digest, Sha256};

use crate::{Bar, Cocycle, Error, Result, SparseDistanceMatrix};

use super::canonical::{bar_bits_equal, basis_class_id, group_id};
use super::model::{PersistentClass, PersistentClassProvenance, PersistentClassSpace};

impl PersistentClassProvenance {
    /// Construct a provenance record from previously recorded digests.
    ///
    /// `class_digest` must be the canonical [`crate::BasisClassId`] bytes for the
    /// class that uses this record.
    pub fn from_parts(
        source_graph_digest: [u8; 32],
        class_digest: [u8; 32],
        interval: Bar,
        modulus: u32,
        scale: f64,
    ) -> Self {
        Self {
            source_graph_digest,
            class_digest,
            interval,
            modulus,
            scale,
        }
    }

    /// Check the class metadata and active graph against this record.
    ///
    /// `class_digest` supplies the [`crate::BasisClassId`] bytes. This method reads
    /// only the field and scale from `cocycle`. [`PersistentClass::validate_provenance`]
    /// also recomputes the identifier from the cocycle terms, group, and basis index.
    pub fn validate(
        &self,
        graph: &SparseDistanceMatrix,
        class_digest: [u8; 32],
        interval: Bar,
        cocycle: &Cocycle,
    ) -> Result<()> {
        self.validate_metadata(class_digest, interval, cocycle)?;
        self.validate_source(source_graph_digest(graph, self.scale))
    }

    fn validate_source(&self, digest: [u8; 32]) -> Result<()> {
        if self.source_graph_digest != digest {
            return Err(Error::InvalidInput(
                "persistent class belongs to a different active graph".into(),
            ));
        }
        Ok(())
    }

    pub(crate) fn validate_metadata(
        &self,
        class_digest: [u8; 32],
        interval: Bar,
        cocycle: &Cocycle,
    ) -> Result<()> {
        if self.class_digest != class_digest {
            return Err(Error::InvalidInput(
                "persistent class identity differs from its provenance".into(),
            ));
        }
        if !bar_bits_equal(self.interval, interval) {
            return Err(Error::InvalidInput(
                "persistent class interval differs from its provenance".into(),
            ));
        }
        if self.modulus != cocycle.modulus {
            return Err(Error::InvalidInput(
                "persistent class field differs from its provenance".into(),
            ));
        }
        if self.scale.to_bits() != cocycle.scale.to_bits() {
            return Err(Error::InvalidInput(
                "persistent class scale differs from its provenance".into(),
            ));
        }
        if !valid_interval_and_scale(interval, self.scale) {
            return Err(Error::InvalidInput(
                "persistent class representative is outside its interval".into(),
            ));
        }
        Ok(())
    }
}

impl PersistentClass {
    /// Source binding for a scalar Rips class, when available.
    pub fn provenance(&self) -> Option<&PersistentClassProvenance> {
        self.provenance.as_ref()
    }

    /// Check that this class belongs to the supplied active graph.
    pub fn validate_provenance(&self, graph: &SparseDistanceMatrix) -> Result<()> {
        let provenance = self.provenance.as_ref().ok_or_else(|| {
            Error::InvalidInput("persistent class has no interval-bound provenance".into())
        })?;
        provenance.validate(graph, *self.id.as_bytes(), self.interval, &self.cocycle)?;
        self.validate_id()
    }

    pub(crate) fn validate_id(&self) -> Result<()> {
        if basis_class_id(self.group_id, self.basis_index, &self.cocycle) != self.id {
            return Err(Error::InvalidInput(
                "persistent class identifier is not canonical".into(),
            ));
        }
        Ok(())
    }
}

impl PersistentClassSpace {
    pub(crate) fn validate_classes(
        &self,
        graph: &SparseDistanceMatrix,
        modulus: u32,
    ) -> Result<()> {
        self.validate_basis_labels(modulus)?;
        let mut source = None;
        for class in &self.basis {
            super::validate_h1_cocycle(graph, &class.cocycle)?;
            if let Some(provenance) = &class.provenance {
                provenance.validate_metadata(
                    *class.id.as_bytes(),
                    self.interval,
                    &class.cocycle,
                )?;
                let digest =
                    source.get_or_insert_with(|| source_graph_digest(graph, class.cocycle.scale));
                provenance.validate_source(*digest)?;
            }
            class.validate_id()?;
        }
        let basis = self.basis.iter().map(|class| &class.cocycle);
        if group_id(self.interval, modulus, basis) != self.id {
            return Err(Error::InvalidInput(
                "class space identifier does not match its basis".into(),
            ));
        }
        Ok(())
    }

    fn validate_basis_labels(&self, modulus: u32) -> Result<()> {
        let Some(first) = self.basis.first() else {
            return Err(Error::InvalidInput("class space has no basis".into()));
        };
        if self.critical_pairs.len() != self.basis.len() {
            return Err(Error::InvalidInput(
                "class space must have one critical pair per basis vector".into(),
            ));
        }
        if !valid_interval_and_scale(self.interval, first.cocycle.scale) {
            return Err(Error::InvalidInput(
                "invalid H1 class interval or representative scale".into(),
            ));
        }
        for (index, class) in self.basis.iter().enumerate() {
            if class.group_id != self.id
                || class.basis_index != index
                || !bar_bits_equal(class.interval, self.interval)
                || class.cocycle.modulus != modulus
                || class.cocycle.scale.to_bits() != first.cocycle.scale.to_bits()
            {
                return Err(Error::InvalidInput(format!(
                    "class at basis index {index} does not match its space"
                )));
            }
        }
        Ok(())
    }
}

fn valid_interval_and_scale(interval: Bar, scale: f64) -> bool {
    interval.dim == 1
        && valid_nonnegative_finite(interval.birth)
        && valid_death(interval.death)
        && (interval.death.is_infinite() || interval.death > interval.birth)
        && valid_nonnegative_finite(scale)
        && scale >= interval.birth
        && (interval.death.is_infinite() || scale < interval.death)
}

fn valid_nonnegative_finite(value: f64) -> bool {
    value.is_finite() && value >= 0.0 && !is_negative_zero(value)
}

fn valid_death(value: f64) -> bool {
    (value.is_finite() && value >= 0.0 && !is_negative_zero(value))
        || (value.is_infinite() && value.is_sign_positive())
}

fn is_negative_zero(value: f64) -> bool {
    value == 0.0 && value.to_bits() != 0
}

pub(crate) fn source_graph_digest(graph: &SparseDistanceMatrix, scale: f64) -> [u8; 32] {
    active_graph_digest(graph.len(), scale, || {
        graph.edges().filter(|&(_, _, value)| value <= scale)
    })
}

pub(super) fn active_graph_digest<I>(
    vertex_count: usize,
    scale: f64,
    active: impl Fn() -> I,
) -> [u8; 32]
where
    I: Iterator<Item = (usize, usize, f64)>,
{
    let mut hash = Sha256::new();
    hash.update(b"holos-persistent-class-source-v1");
    hash.update((vertex_count as u64).to_be_bytes());
    hash.update(scale.to_bits().to_be_bytes());
    hash.update((active().count() as u64).to_be_bytes());
    for (u, v, value) in active() {
        hash.update((u as u64).to_be_bytes());
        hash.update((v as u64).to_be_bytes());
        hash.update(value.to_bits().to_be_bytes());
    }
    hash.finalize().into()
}
