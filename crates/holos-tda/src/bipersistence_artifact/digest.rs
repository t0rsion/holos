use sha2::{Digest, Sha256};

use crate::Result;

use super::model::BipersistenceArtifact;
use super::wire::encode_payload;

impl BipersistenceArtifact {
    pub(super) fn compute_digest(&self) -> Result<[u8; 32]> {
        Ok(hash_payload(&encode_payload(self)?))
    }
}

pub(super) fn hash_payload(payload: &[u8]) -> [u8; 32] {
    let mut hash = Sha256::new();
    hash.update(b"holos-bipersistence-v2");
    hash.update(payload);
    hash.finalize().into()
}
