//! Bounded big-endian byte cursor and writers shared by the binary artifact
//! formats.

use std::fmt;

use crate::Error;
use crate::certificate::CertificateError;
use crate::persistent_coordinate_artifact::PersistentCoordinateArtifactError;

/// Failure while reading or writing a wire integer.
///
/// Each format converts it into its own error type with `?`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum WireError {
    Truncated {
        position: usize,
        wanted: usize,
    },
    ExceedsUsize,
    ExceedsU64(&'static str),
    OverLimit {
        label: &'static str,
        value: usize,
        limit: usize,
    },
    TooShort {
        label: &'static str,
        required: usize,
        remaining: usize,
    },
    Trailing(usize),
}

impl fmt::Display for WireError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::Truncated { position, wanted } => {
                write!(
                    f,
                    "truncated at byte {position} while reading {wanted} bytes"
                )
            }
            Self::ExceedsUsize => write!(f, "wire integer does not fit usize"),
            Self::ExceedsU64(label) => write!(f, "{label} does not fit the wire integer"),
            Self::OverLimit {
                label,
                value,
                limit,
            } => write!(f, "{label} {value} exceeds its limit {limit}"),
            Self::TooShort {
                label,
                required,
                remaining,
            } => write!(
                f,
                "{label} requires at least {required} bytes, only {remaining} remain"
            ),
            Self::Trailing(count) => write!(f, "{count} trailing bytes after the payload"),
        }
    }
}

impl From<WireError> for Error {
    fn from(error: WireError) -> Self {
        Self::InvalidInput(error.to_string())
    }
}

impl From<WireError> for CertificateError {
    fn from(error: WireError) -> Self {
        Self::new(error.to_string())
    }
}

impl From<WireError> for PersistentCoordinateArtifactError {
    fn from(error: WireError) -> Self {
        Self::new(error.to_string())
    }
}

pub(crate) trait WireSink {
    fn put(&mut self, bytes: &[u8]);
}

impl WireSink for Vec<u8> {
    fn put(&mut self, bytes: &[u8]) {
        self.extend_from_slice(bytes);
    }
}

impl WireSink for sha2::Sha256 {
    fn put(&mut self, bytes: &[u8]) {
        sha2::Digest::update(self, bytes);
    }
}

pub(crate) fn put_u16(out: &mut impl WireSink, value: u16) {
    out.put(&value.to_be_bytes());
}

pub(crate) fn put_u32(out: &mut impl WireSink, value: u32) {
    out.put(&value.to_be_bytes());
}

pub(crate) fn put_u64(out: &mut impl WireSink, value: u64) {
    out.put(&value.to_be_bytes());
}

pub(crate) fn put_f64(out: &mut impl WireSink, value: f64) {
    put_u64(out, value.to_bits());
}

/// Writes `value` as a `u64`. `label` names the field in the error.
pub(crate) fn put_usize(
    out: &mut impl WireSink,
    value: usize,
    label: &'static str,
) -> Result<(), WireError> {
    put_u64(
        out,
        u64::try_from(value).map_err(|_| WireError::ExceedsU64(label))?,
    );
    Ok(())
}

/// Cursor over a byte slice. Every read checks the remaining length.
pub(crate) struct Reader<'a> {
    bytes: &'a [u8],
    position: usize,
}

impl<'a> Reader<'a> {
    pub(crate) fn new(bytes: &'a [u8]) -> Self {
        Self { bytes, position: 0 }
    }

    pub(crate) fn remaining(&self) -> usize {
        self.bytes.len() - self.position
    }

    pub(crate) fn take(&mut self, count: usize) -> Result<&'a [u8], WireError> {
        let Some(value) = self.bytes[self.position..].get(..count) else {
            return Err(WireError::Truncated {
                position: self.position,
                wanted: count,
            });
        };
        self.position += count;
        Ok(value)
    }

    pub(crate) fn u8(&mut self) -> Result<u8, WireError> {
        Ok(self.take(1)?[0])
    }

    pub(crate) fn u16(&mut self) -> Result<u16, WireError> {
        Ok(u16::from_be_bytes(self.array()?))
    }

    pub(crate) fn u32(&mut self) -> Result<u32, WireError> {
        Ok(u32::from_be_bytes(self.array()?))
    }

    pub(crate) fn u64(&mut self) -> Result<u64, WireError> {
        Ok(u64::from_be_bytes(self.array()?))
    }

    pub(crate) fn f64(&mut self) -> Result<f64, WireError> {
        Ok(f64::from_bits(self.u64()?))
    }

    pub(crate) fn usize(&mut self) -> Result<usize, WireError> {
        usize::try_from(self.u64()?).map_err(|_| WireError::ExceedsUsize)
    }

    pub(crate) fn array32(&mut self) -> Result<[u8; 32], WireError> {
        self.array()
    }

    /// Reads a `usize` that must not exceed `limit`.
    pub(crate) fn bounded_usize(
        &mut self,
        label: &'static str,
        limit: usize,
    ) -> Result<usize, WireError> {
        let value = self.usize()?;
        if value > limit {
            return Err(WireError::OverLimit {
                label,
                value,
                limit,
            });
        }
        Ok(value)
    }

    /// Checks that `count` records of at least `width` bytes can still follow.
    pub(crate) fn require(
        &self,
        count: usize,
        width: usize,
        label: &'static str,
    ) -> Result<(), WireError> {
        let required = count.saturating_mul(width);
        let remaining = self.remaining();
        if required > remaining {
            return Err(WireError::TooShort {
                label,
                required,
                remaining,
            });
        }
        Ok(())
    }

    pub(crate) fn finish(&self) -> Result<(), WireError> {
        match self.remaining() {
            0 => Ok(()),
            count => Err(WireError::Trailing(count)),
        }
    }

    fn array<const N: usize>(&mut self) -> Result<[u8; N], WireError> {
        let mut value = [0; N];
        value.copy_from_slice(self.take(N)?);
        Ok(value)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn integers_round_trip_in_big_endian_order() {
        let mut out = Vec::new();
        put_u16(&mut out, 0x0102);
        put_u32(&mut out, 0x0304_0506);
        put_f64(&mut out, 1.5);
        put_usize(&mut out, 7, "count").unwrap();
        assert_eq!(&out[..6], &[1, 2, 3, 4, 5, 6]);
        let mut reader = Reader::new(&out);
        assert_eq!(reader.u16().unwrap(), 0x0102);
        assert_eq!(reader.u32().unwrap(), 0x0304_0506);
        assert_eq!(reader.f64().unwrap(), 1.5);
        assert_eq!(reader.usize().unwrap(), 7);
        reader.finish().unwrap();
    }

    #[test]
    fn reads_past_the_end_fail_without_advancing() {
        let mut reader = Reader::new(&[1, 2, 3]);
        assert_eq!(
            reader.u32(),
            Err(WireError::Truncated {
                position: 0,
                wanted: 4
            })
        );
        assert!(reader.take(usize::MAX).is_err());
        assert_eq!(reader.u8().unwrap(), 1);
        assert_eq!(reader.finish(), Err(WireError::Trailing(2)));
    }

    #[test]
    fn limits_and_minimum_lengths_are_enforced() {
        let mut out = Vec::new();
        put_usize(&mut out, 9, "count").unwrap();
        let mut reader = Reader::new(&out);
        assert_eq!(
            reader.bounded_usize("count", 8),
            Err(WireError::OverLimit {
                label: "count",
                value: 9,
                limit: 8
            })
        );
        let reader = Reader::new(&[0; 8]);
        assert!(reader.require(1, 8, "records").is_ok());
        assert!(reader.require(2, 8, "records").is_err());
        assert!(reader.require(usize::MAX, 8, "records").is_err());
    }
}
