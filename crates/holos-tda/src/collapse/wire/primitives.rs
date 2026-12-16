use sha2::{Digest, Sha256};

use super::model::ArtifactError;
use crate::wire::{Reader, put_f64};

pub(crate) fn graph_digest(vertices: usize, edges: &[(usize, usize, f64)]) -> [u8; 32] {
    let mut hash = Sha256::new();
    hash.update(b"holos-collapse-graph-v1");
    hash.update((vertices as u64).to_be_bytes());
    hash.update((edges.len() as u64).to_be_bytes());
    for &(u, v, value) in edges {
        hash.update((u as u64).to_be_bytes());
        hash.update((v as u64).to_be_bytes());
        hash.update(value.to_bits().to_be_bytes());
    }
    hash.finalize().into()
}

pub(super) fn put_optional_f64(out: &mut Vec<u8>, value: Option<f64>) {
    match value {
        None => out.push(0),
        Some(value) => {
            out.push(1);
            put_f64(out, value);
        }
    }
}

pub(super) fn read_optional_f64(reader: &mut Reader<'_>) -> Result<Option<f64>, ArtifactError> {
    match reader.u8()? {
        0 => Ok(None),
        1 => Ok(Some(reader.f64()?)),
        tag => Err(ArtifactError::new(format!(
            "unknown optional-integer tag {tag}"
        ))),
    }
}
