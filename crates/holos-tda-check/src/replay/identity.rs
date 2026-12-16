use sha2::{Digest, Sha256};

use crate::ProofBar;

use super::CocycleTerm;

pub(crate) fn group_id(
    interval: ProofBar,
    modulus: u32,
    scale: f64,
    basis: &[Vec<CocycleTerm>],
) -> [u8; 32] {
    let mut hash = Sha256::new();
    hash.update(b"holos-h1-class-space-v1");
    hash.update((interval.dimension as u64).to_be_bytes());
    hash.update(interval.birth.to_bits().to_be_bytes());
    hash.update(interval.death.to_bits().to_be_bytes());
    hash.update(modulus.to_be_bytes());
    hash.update((basis.len() as u64).to_be_bytes());
    for terms in basis {
        hash.update(scale.to_bits().to_be_bytes());
        hash.update((terms.len() as u64).to_be_bytes());
        for term in terms {
            hash.update((term.u as u64).to_be_bytes());
            hash.update((term.v as u64).to_be_bytes());
            hash.update(term.coefficient.to_be_bytes());
        }
    }
    hash.finalize().into()
}

pub(crate) fn basis_class_id(
    group: [u8; 32],
    basis_index: usize,
    scale: f64,
    terms: &[CocycleTerm],
) -> [u8; 32] {
    let mut hash = Sha256::new();
    hash.update(b"holos-h1-basis-class-v1");
    hash.update(group);
    hash.update((basis_index as u64).to_be_bytes());
    hash.update(scale.to_bits().to_be_bytes());
    for term in terms {
        hash.update((term.u as u64).to_be_bytes());
        hash.update((term.v as u64).to_be_bytes());
        hash.update(term.coefficient.to_be_bytes());
    }
    hash.finalize().into()
}
