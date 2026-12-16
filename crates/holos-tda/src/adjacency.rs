//! Adjacency rows for filtration sweeps.

use crate::distances::Distances;

/// One bit per ordered vertex pair.
#[derive(Clone)]
pub(crate) struct Rows {
    words: usize,
    bits: Vec<u64>,
}

impl Rows {
    pub(crate) fn new(n: usize) -> Self {
        let words = n.div_ceil(64);
        Self {
            words,
            bits: vec![0u64; n * words],
        }
    }

    pub(crate) fn row(&self, u: usize) -> &[u64] {
        &self.bits[u * self.words..(u + 1) * self.words]
    }

    pub(crate) fn flip(&mut self, u: usize, v: usize) {
        self.bits[u * self.words + v / 64] ^= 1 << (v % 64);
    }

    /// Set the edge `(u, v)` in both rows.
    #[inline]
    pub(crate) fn set(&mut self, u: usize, v: usize) {
        self.bits[u * self.words + v / 64] |= 1 << (v % 64);
        self.bits[v * self.words + u / 64] |= 1 << (u % 64);
    }

    pub(crate) fn has_common_neighbor(&self, u: usize, v: usize) -> bool {
        self.row(u)
            .iter()
            .zip(self.row(v))
            .rev()
            .any(|(&a, &b)| a & b != 0)
    }

    /// With tied edge weights, the largest common neighbor through d
    /// must also give (u, v) as the latest facet at that diameter.
    pub(crate) fn pairs_edge(&self, dist: &impl Distances, u: usize, v: usize, d: f64) -> bool {
        debug_assert!(u < v);
        let ru = self.row(u);
        let rv = self.row(v);
        for k in (0..self.words).rev() {
            let mut common = ru[k] & rv[k];
            while common != 0 {
                let bit = 63 - common.leading_zeros() as usize;
                let w = k * 64 + bit;
                let du = dist.get(u, w);
                let dv = dist.get(v, w);
                if du <= d && dv <= d {
                    return if w > v {
                        true
                    } else if w > u {
                        du < d
                    } else {
                        du < d && dv < d
                    };
                }
                common &= !(1u64 << bit);
            }
        }
        false
    }
}
