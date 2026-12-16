use sha2::{Digest, Sha256};

use super::model::ProofError;

const SHA256_BYTES: usize = 32;
const F64_BITS_CODEC: u8 = 1;

/// Bounds-checked big-endian cursor over one envelope.
pub(crate) struct Reader<'a> {
    bytes: &'a [u8],
    position: usize,
}

impl<'a> Reader<'a> {
    pub(crate) fn new(bytes: &'a [u8]) -> Self {
        Self { bytes, position: 0 }
    }

    pub(crate) fn from_envelope(
        bytes: &'a [u8],
        maximum: usize,
        digest_prefix: &[u8],
        length_error: &str,
        digest_error: &str,
    ) -> Result<(Self, [u8; SHA256_BYTES]), ProofError> {
        if bytes.len() < SHA256_BYTES || bytes.len() > maximum {
            return Err(ProofError::new(length_error));
        }
        let (payload, digest) = bytes.split_at(bytes.len() - SHA256_BYTES);
        let mut hash = Sha256::new();
        hash.update(digest_prefix);
        hash.update(payload);
        let expected: [u8; SHA256_BYTES] = hash.finalize().into();
        if digest != expected.as_slice() {
            return Err(ProofError::new(digest_error));
        }
        Ok((Self::new(payload), expected))
    }

    pub(crate) fn require_header(
        &mut self,
        magic: &[u8; 8],
        version: u16,
        error: &str,
    ) -> Result<(), ProofError> {
        if self.take(magic.len())? != magic
            || self.u16()? != version
            || self.u8()? != F64_BITS_CODEC
        {
            return Err(ProofError::new(error));
        }
        Ok(())
    }

    pub(crate) fn finish(self, error: &str) -> Result<(), ProofError> {
        if self.remaining() != 0 {
            return Err(ProofError::new(error));
        }
        Ok(())
    }

    pub(crate) fn remaining(&self) -> usize {
        self.bytes.len() - self.position
    }

    pub(crate) fn require_bytes(
        &self,
        count: usize,
        minimum_width: usize,
        label: &str,
    ) -> Result<(), ProofError> {
        let required = count.checked_mul(minimum_width).ok_or_else(|| {
            ProofError::new(format!("{label} minimum byte count overflows usize"))
        })?;
        if required > self.remaining() {
            return Err(ProofError::new(format!(
                "{label} requires at least {required} bytes, only {} remain",
                self.remaining()
            )));
        }
        Ok(())
    }

    pub(crate) fn take(&mut self, count: usize) -> Result<&'a [u8], ProofError> {
        let end = self
            .position
            .checked_add(count)
            .ok_or_else(|| ProofError::new("byte position overflows usize"))?;
        if end > self.bytes.len() {
            return Err(ProofError::new("truncated envelope"));
        }
        let value = &self.bytes[self.position..end];
        self.position = end;
        Ok(value)
    }

    pub(crate) fn u8(&mut self) -> Result<u8, ProofError> {
        Ok(self.take(1)?[0])
    }

    pub(crate) fn u16(&mut self) -> Result<u16, ProofError> {
        Ok(u16::from_be_bytes(
            self.take(2)?.try_into().expect("two-byte slice"),
        ))
    }

    pub(crate) fn u32(&mut self) -> Result<u32, ProofError> {
        Ok(u32::from_be_bytes(
            self.take(4)?.try_into().expect("four-byte slice"),
        ))
    }

    pub(crate) fn u64(&mut self) -> Result<u64, ProofError> {
        Ok(u64::from_be_bytes(
            self.take(8)?.try_into().expect("eight-byte slice"),
        ))
    }

    pub(crate) fn usize(&mut self) -> Result<usize, ProofError> {
        usize::try_from(self.u64()?).map_err(|_| ProofError::new("wire integer does not fit usize"))
    }

    pub(crate) fn bounded_usize(&mut self, label: &str, limit: usize) -> Result<usize, ProofError> {
        let value = self.usize()?;
        if value > limit {
            return Err(ProofError::new(format!(
                "{label} {value} exceeds the limit {limit}"
            )));
        }
        Ok(value)
    }

    pub(crate) fn array32(&mut self) -> Result<[u8; 32], ProofError> {
        Ok(self.take(32)?.try_into().expect("32-byte slice"))
    }
}
