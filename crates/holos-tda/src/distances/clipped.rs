//! Lower distances selected by an explicit cutoff.

use super::LowerTriangle;
use super::construction::{condensed_size, validate_condensed};
use crate::{DistanceMatrix, Error, Result};

#[cfg(test)]
mod tests;

/// Bit i records whether the weight at condensed index i is in the packed array.
pub(crate) struct Selection {
    cutoff: f64,
    count: usize,
    bits: Vec<u64>,
    weights: Vec<f64>,
}

impl Selection {
    pub(crate) fn new(cutoff: f64) -> Self {
        debug_assert!(cutoff.is_finite() && cutoff >= 0.0);
        Self {
            cutoff,
            count: 0,
            bits: Vec::new(),
            weights: Vec::new(),
        }
    }

    pub(crate) fn empty_chunk(&self) -> Self {
        Self::new(self.cutoff)
    }

    pub(crate) fn from_prefix(cutoff: f64, mut values: Vec<f64>) -> Self {
        let mut packed = Self::new(cutoff);
        values.retain(|&d| packed.record(d));
        packed.weights = values;
        packed
    }

    pub(crate) fn push(&mut self, d: f64) {
        if self.record(d) {
            self.weights.push(d);
        }
    }

    fn record(&mut self, d: f64) -> bool {
        let bit = self.count % 64;
        if bit == 0 {
            self.bits.push(0);
        }
        self.count = self.count.saturating_add(1);
        // NaNs and negative weights must survive until the shape check.
        if d > self.cutoff {
            return false;
        }
        *self.bits.last_mut().unwrap() |= 1 << bit;
        true
    }

    pub(crate) fn append(&mut self, chunk: Self) -> Result<()> {
        debug_assert_eq!(self.cutoff, chunk.cutoff);
        let shift = self.count % 64;
        self.count = self
            .count
            .checked_add(chunk.count)
            .ok_or_else(|| Error::InvalidInput("too many condensed distances".into()))?;
        if shift == 0 {
            self.bits.extend(chunk.bits);
        } else {
            // Carry the high bits into the next word. Only the final word may be partial.
            let mut tail = self.bits.pop().unwrap();
            for word in chunk.bits {
                self.bits.push(tail | (word << shift));
                tail = word >> (64 - shift);
            }
            if self.bits.len() < self.count.div_ceil(64) {
                self.bits.push(tail);
            }
        }
        self.weights.extend(chunk.weights);
        Ok(())
    }

    pub(crate) fn finish(mut self) -> Result<Clipped> {
        let n = condensed_size(self.count)?;
        validate_condensed(&mut self.weights, |i| positions(&self.bits).nth(i).unwrap())?;
        let mut total = 0;
        let rank = self
            .bits
            .iter()
            .map(|word| {
                let offset = total;
                total += word.count_ones() as usize;
                offset
            })
            .collect();
        debug_assert_eq!(total, self.weights.len());
        Ok(Clipped {
            n,
            entries: self,
            rank,
        })
    }
}

fn positions(bits: &[u64]) -> impl Iterator<Item = usize> + '_ {
    bits.iter().copied().enumerate().flat_map(|(i, mut word)| {
        std::iter::from_fn(move || {
            if word == 0 {
                return None;
            }
            let pos = i * 64 + word.trailing_zeros() as usize;
            word &= word - 1;
            Some(pos)
        })
    })
}

/// All vertices and the finite weights admitted by the reader.
pub(crate) struct Clipped {
    n: usize,
    entries: Selection,
    // The number of retained weights before each word.
    rank: Vec<usize>,
}

impl Clipped {
    pub(crate) fn cutoff(&self) -> f64 {
        self.entries.cutoff
    }

    pub(crate) fn num_edges(&self) -> usize {
        self.entries.weights.len()
    }

    pub(crate) fn into_graph(self) -> Result<crate::SparseDistanceMatrix> {
        self.graph_at(self.cutoff())
    }

    pub(crate) fn into_dense(self) -> Result<DistanceMatrix> {
        let Selection {
            count,
            bits,
            mut weights,
            ..
        } = self.entries;
        if weights.len() < count {
            if count > isize::MAX as usize / size_of::<f64>() {
                return Err(Error::InvalidInput(
                    "too many points for a dense distance matrix".into(),
                ));
            }
            // Each packed index is at most its original index. A reverse pass
            // can expand the triangle without overwriting an unread weight.
            let mut end = weights.len();
            weights.resize(count, f64::INFINITY);
            for i in (0..count).rev() {
                weights[i] = if bits[i / 64] & (1 << (i % 64)) == 0 {
                    f64::INFINITY
                } else {
                    end -= 1;
                    weights[end]
                };
            }
        }
        Ok(DistanceMatrix {
            n: self.n,
            data: weights,
            square: false,
        })
    }
}

impl LowerTriangle for Clipped {
    fn len(&self) -> usize {
        self.n
    }

    fn get(&self, i: usize, j: usize) -> f64 {
        if i == j {
            return 0.0;
        }
        let row = i.max(j);
        let index = (row as u128 * (row - 1) as u128 / 2) as usize + i.min(j);
        let word = self.entries.bits[index / 64];
        let bit = 1u64 << (index % 64);
        if word & bit == 0 {
            return f64::INFINITY;
        }
        self.entries.weights[self.rank[index / 64] + (word & (bit - 1)).count_ones() as usize]
    }

    fn count_edges_at(&self, threshold: f64) -> usize {
        self.entries
            .weights
            .iter()
            .filter(|&&d| d <= threshold)
            .count()
    }

    fn edges_at(&self, threshold: f64) -> impl Iterator<Item = (usize, usize, f64)> + '_ {
        let mut row = 1;
        let mut start = 0;
        self.entries
            .weights
            .iter()
            .zip(positions(&self.entries.bits))
            .filter(move |&(&d, _)| d <= threshold)
            .map(move |(&d, i)| {
                while i - start >= row {
                    start += row;
                    row += 1;
                }
                (row, i - start, d)
            })
    }
}
