//! Combinatorial number system: a d-simplex with vertices v0 < ... < vd is
//! the integer sum C(v_i, i+1). Enumerator state machines follow ripser's
//! conventions exactly.

use crate::field::index_limit;
use crate::solver::validate_modulus;
use crate::{Error, Result};

pub struct BinomialTable {
    table: Vec<u64>,
    n: usize,
    k_max: usize,
}

/// Return whether C(n, k) is at most `limit`, without overflow.
///
/// The running product after step i is C(n - k + i, i). It never decreases,
/// so the loop stops at the first value above `limit`. Each product stays
/// below 2^128 because the previous value is at most `limit` and the factor
/// fits in 64 bits.
fn binomial_at_most(n: usize, k: usize, limit: u64) -> bool {
    if k > n {
        return true;
    }
    let k = k.min(n - k);
    let limit = u128::from(limit);
    let mut c: u128 = 1;
    for i in 1..=k {
        c = c * (n - k + i) as u128 / i as u128;
        if c > limit {
            return false;
        }
    }
    true
}

/// Every order through `k_max` needs to fit beside the coefficient.
/// Row n peaks at its middle, even when C(n, k_max) is small.
fn index_fits(n: usize, k_max: usize, limit: u64) -> bool {
    binomial_at_most(n, k_max.min(n / 2), limit)
}

/// Return the largest `n` for which [`index_fits`] holds.
///
/// The predicate is monotone in `n` and holds at 0. A doubling search finds
/// an upper bound, then bisection finds the largest passing `n`.
fn max_points(k_max: usize, limit: u64) -> usize {
    let mut lo: usize = 0;
    let mut step = k_max.max(1);
    let mut hi = loop {
        let next = lo.saturating_add(step);
        if !index_fits(next, k_max, limit) {
            break next;
        }
        if next == usize::MAX {
            return next;
        }
        lo = next;
        step = step.saturating_mul(2);
    };
    while hi - lo > 1 {
        let mid = lo + (hi - lo) / 2;
        if index_fits(mid, k_max, limit) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    lo
}

/// Return the most points whose simplex indices fit an engine entry.
///
/// The engine numbers simplices of every dimension through `max_dim + 1`.
/// For n points, the largest count is C(n, min(`max_dim + 2`, floor(n / 2))).
/// Over an odd prime the entry also holds the coefficient, which leaves fewer
/// index bits than Z/2 has. For `max_dim` 2, Z/2 allows 145,056 points and
/// Z/32749 allows 10,782.
///
/// The result bounds the index capacity only. It is not an estimate of
/// memory or running time, and an input below the bound can still be too
/// large to run.
///
/// # Errors
///
/// Returns [`Error::InvalidInput`] if `modulus` is not a prime below 32768 or
/// if `max_dim + 2` overflows `usize`.
pub fn max_vertices(max_dim: usize, modulus: u32) -> Result<usize> {
    validate_modulus(modulus)?;
    let k_max = max_dim
        .checked_add(2)
        .ok_or_else(|| Error::InvalidInput(format!("max_dim {max_dim} is too large")))?;
    Ok(max_points(k_max, index_limit(modulus)))
}

impl BinomialTable {
    pub(crate) fn checked_len(n: usize, k_max: usize, modulus: u32) -> Result<usize> {
        let limit = index_limit(modulus);
        if !index_fits(n, k_max, limit) {
            return Err(Error::IndexOverflow {
                n,
                dim: k_max.saturating_sub(2),
                modulus,
                max_vertices: max_points(k_max, limit),
            });
        }
        n.checked_add(1)
            .zip(k_max.checked_add(1))
            .and_then(|(rows, cols)| rows.checked_mul(cols))
            .ok_or_else(|| {
                Error::InvalidInput(format!("binomial table for {n} points is too large"))
            })
    }

    /// Build the table of C(i, j) for i <= n, j <= k_max.
    ///
    /// `modulus` selects the index limit of an engine entry. Pass 2 when the
    /// caller packs no coefficient next to the index. Returns
    /// [`Error::IndexOverflow`] before allocation if any table entry exceeds
    /// that limit.
    pub fn new(n: usize, k_max: usize, modulus: u32) -> Result<Self> {
        let len = Self::checked_len(n, k_max, modulus)?;
        // The table is k-major: C(i, j) sits at j * (n + 1) + i. The
        // enumerators sweep i downward with j fixed, so that layout reads
        // one cache line per eight lookups whatever k_max is.
        let mut table = vec![0u64; len];
        for i in 0..=n {
            table[i] = 1;
            for j in 1..=k_max.min(i) {
                table[j * (n + 1) + i] =
                    table[(j - 1) * (n + 1) + i - 1] + table[j * (n + 1) + i - 1];
            }
        }
        Ok(Self { table, n, k_max })
    }

    #[inline]
    pub fn get(&self, n: usize, k: usize) -> u64 {
        debug_assert!(k <= self.k_max && n <= self.n);
        if n < k {
            0
        } else {
            self.table[k * (self.n + 1) + n]
        }
    }

    #[cfg(test)]
    pub fn rank(&self, vertices_ascending: &[usize]) -> u64 {
        vertices_ascending
            .iter()
            .enumerate()
            .map(|(i, &v)| self.get(v, i + 1))
            .sum()
    }

    /// Return the largest j <= upper with C(j, k) <= idx.
    #[inline]
    pub fn max_vertex(&self, idx: u64, k: usize, upper: usize) -> usize {
        let mut lo = k - 1;
        let mut hi = upper;
        while hi > lo {
            let mid = lo + (hi - lo).div_ceil(2);
            if self.get(mid, k) <= idx {
                lo = mid;
            } else {
                hi = mid - 1;
            }
        }
        lo
    }

    /// Return the two vertices of the edge with the given index, the lower
    /// one first. `n` is the point count.
    ///
    /// This is [`BinomialTable::unrank`] at dimension 1, and it gives the
    /// same pair. The upper vertex is the largest v with C(v, 2) at or below
    /// the index. C(v, 2) <= index is v * v - v - 2 * index <= 0. That
    /// vertex is the floor of (1 + sqrt(1 + 8 * index)) / 2. A square root
    /// replaces the search over the table. The integer square root gives
    /// that floor exactly: no odd integer lies between a root and its own
    /// floor, so halving the floor and halving the root agree. Halving
    /// (1 + root) is `root.div_ceil(2)`.
    #[inline]
    pub fn unrank_edge(&self, index: u64, n: usize) -> (usize, usize) {
        debug_assert!(self.k_max >= 2 && n >= 2 && n <= self.n);
        debug_assert!(index < self.get(n, 2));
        let root = if index <= (u64::MAX - 1) / 8 {
            (8 * index + 1).isqrt()
        } else {
            (8 * (index as u128) + 1).isqrt() as u64
        };
        let upper = root.div_ceil(2) as usize;
        ((index - self.get(upper, 2)) as usize, upper)
    }

    /// Write the vertices of the simplex with the given index into `out`,
    /// ascending.
    pub fn unrank(&self, mut idx: u64, dim: usize, n: usize, out: &mut Vec<usize>) {
        out.resize(dim + 1, 0);
        if dim == 0 {
            out[0] = idx as usize;
            return;
        }
        let mut limit = n;
        for (i, vertex) in out.iter_mut().enumerate().skip(2).rev() {
            limit = self.max_vertex(idx, i + 1, limit - 1);
            idx -= self.get(limit, i + 1);
            *vertex = limit;
        }
        // The remaining index ranks an edge below every vertex already decoded.
        (out[0], out[1]) = self.unrank_edge(idx, limit);
    }
}

/// Enumerates cofacets of a simplex in decreasing order of the added vertex.
///
/// That order is decreasing cofacet index. `next_upper` restricts to
/// cofacets whose added vertex exceeds every simplex vertex. Over all
/// d-simplices, `next_upper` generates each (d+1)-simplex exactly once.
pub struct CofacetIter<'a> {
    bt: &'a BinomialTable,
    idx_below: u64,
    idx_above: u64,
    j: usize,
    k: usize,
    exhausted: bool,
}

impl<'a> CofacetIter<'a> {
    pub fn new(bt: &'a BinomialTable, index: u64, dim: usize, n: usize) -> Self {
        Self {
            bt,
            idx_below: index,
            idx_above: 0,
            j: n.saturating_sub(1),
            k: dim + 1,
            exhausted: n == 0,
        }
    }

    #[inline]
    fn advance(&mut self) {
        while self.j >= self.k && self.bt.get(self.j, self.k) <= self.idx_below {
            self.idx_below -= self.bt.get(self.j, self.k);
            self.idx_above += self.bt.get(self.j, self.k + 1);
            self.j -= 1;
            self.k -= 1;
        }
    }

    /// Yield the next cofacet as (cofacet_index, added_vertex, k), where k
    /// is the enumerator position at yield time. The coboundary coefficient
    /// of the cofacet is (-1)^k (ripser's `k & 1 ? modulus - 1 : 1`).
    pub fn next_all(&mut self) -> Option<(u64, usize, usize)> {
        if self.exhausted || self.j < self.k {
            return None;
        }
        self.advance();
        if self.j < self.k {
            return None;
        }
        let index = self.idx_above + self.bt.get(self.j, self.k + 1) + self.idx_below;
        let vertex = self.j;
        if self.j == 0 {
            self.exhausted = true;
        } else {
            self.j -= 1;
        }
        Some((index, vertex, self.k))
    }

    /// Yield the next cofacet whose added vertex exceeds every simplex
    /// vertex.
    pub fn next_upper(&mut self) -> Option<(u64, usize)> {
        if self.exhausted || self.j < self.k || self.bt.get(self.j, self.k) <= self.idx_below {
            return None;
        }
        let index = self.idx_above + self.bt.get(self.j, self.k + 1) + self.idx_below;
        let vertex = self.j;
        if self.j == 0 {
            self.exhausted = true;
        } else {
            self.j -= 1;
        }
        Some((index, vertex))
    }
}

/// Enumerates facets of a simplex, removing vertices from the highest
/// position downward. Each step searches for the removed vertex. The shipped
/// walk in `reduce.rs` takes the same indices from the vertices; this
/// iterator is the reference that walk is tested against.
#[cfg(test)]
pub struct FacetIter<'a> {
    bt: &'a BinomialTable,
    idx_below: u64,
    idx_above: u64,
    j: usize,
    k: isize,
}

#[cfg(test)]
impl<'a> FacetIter<'a> {
    pub fn new(bt: &'a BinomialTable, index: u64, dim: usize, n: usize) -> Self {
        Self {
            bt,
            idx_below: index,
            idx_above: 0,
            j: n - 1,
            k: dim as isize,
        }
    }
}

/// Items are (facet_index, removed_vertex, k) where k is the removed
/// vertex's position in the simplex. The boundary coefficient of the facet
/// is (-1)^k.
#[cfg(test)]
impl Iterator for FacetIter<'_> {
    type Item = (u64, usize, usize);

    fn next(&mut self) -> Option<(u64, usize, usize)> {
        if self.k < 0 {
            return None;
        }
        let k = self.k as usize;
        self.j = self.bt.max_vertex(self.idx_below, k + 1, self.j);
        let removed = self.j;
        let face_index = self.idx_below - self.bt.get(self.j, k + 1) + self.idx_above;
        self.idx_below -= self.bt.get(self.j, k + 1);
        self.idx_above += self.bt.get(self.j, k);
        self.k -= 1;
        Some((face_index, removed, k))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // Independent of BinomialTable: its own Pascal-triangle binomial, so
    // enumerator tests never validate rank against itself.
    fn naive_binomial(n: usize, k: usize) -> u64 {
        let mut row = vec![0u64; k + 1];
        row[0] = 1;
        for _ in 0..n {
            for j in (1..=k).rev() {
                row[j] += row[j - 1];
            }
        }
        row[k]
    }

    fn naive_rank(vertices: &[usize]) -> u64 {
        vertices
            .iter()
            .enumerate()
            .map(|(i, &v)| naive_binomial(v, i + 1))
            .sum()
    }

    fn combinations(n: usize, k: usize) -> Vec<Vec<usize>> {
        let mut out = Vec::new();
        let mut current = Vec::new();
        fn rec(
            start: usize,
            n: usize,
            k: usize,
            current: &mut Vec<usize>,
            out: &mut Vec<Vec<usize>>,
        ) {
            if current.len() == k {
                out.push(current.clone());
                return;
            }
            for v in start..n {
                current.push(v);
                rec(v + 1, n, k, current, out);
                current.pop();
            }
        }
        rec(0, n, k, &mut current, &mut out);
        out
    }

    #[test]
    fn rank_unrank_round_trip() {
        let n = 9;
        let bt = BinomialTable::new(n, 5, 2).unwrap();
        for dim in 0..=3 {
            let mut seen = std::collections::HashSet::new();
            let mut buf = Vec::new();
            for verts in combinations(n, dim + 1) {
                let idx = bt.rank(&verts);
                assert_eq!(idx, naive_rank(&verts), "rank disagrees with naive sum");
                assert!(seen.insert(idx), "rank collision at {verts:?}");
                bt.unrank(idx, dim, n, &mut buf);
                assert_eq!(buf, verts);
            }
            assert_eq!(seen.len(), combinations(n, dim + 1).len());
        }
    }

    #[test]
    fn cofacets_match_direct_ranks_and_descend() {
        let n = 8;
        let bt = BinomialTable::new(n, 5, 2).unwrap();
        for dim in 0..=2 {
            for verts in combinations(n, dim + 1) {
                let idx = bt.rank(&verts);
                let mut iter = CofacetIter::new(&bt, idx, dim, n);
                let mut got = Vec::new();
                while let Some((ci, v, k)) = iter.next_all() {
                    assert!(!verts.contains(&v));
                    let mut cv = verts.clone();
                    cv.push(v);
                    cv.sort_unstable();
                    assert_eq!(ci, naive_rank(&cv), "cofacet index mismatch");
                    assert_eq!(k, cv.iter().position(|&x| x == v).unwrap());
                    got.push((ci, v));
                }
                assert_eq!(got.len(), n - (dim + 1));
                for w in got.windows(2) {
                    assert!(w[0].0 > w[1].0, "cofacet indices must strictly descend");
                }
            }
        }
    }

    #[test]
    fn upper_cofacets_are_exactly_above_max_vertex() {
        let n = 8;
        let bt = BinomialTable::new(n, 5, 2).unwrap();
        for dim in 0..=2 {
            for verts in combinations(n, dim + 1) {
                let idx = bt.rank(&verts);
                let max_v = *verts.last().unwrap();
                let mut iter = CofacetIter::new(&bt, idx, dim, n);
                let mut got = Vec::new();
                while let Some((_, v)) = iter.next_upper() {
                    got.push(v);
                }
                let expected: Vec<usize> = (max_v + 1..n).rev().collect();
                assert_eq!(got, expected);
            }
        }
    }

    #[test]
    fn facets_match_direct_ranks() {
        let n = 8;
        let bt = BinomialTable::new(n, 5, 2).unwrap();
        for dim in 1..=3 {
            for verts in combinations(n, dim + 1) {
                let idx = bt.rank(&verts);
                let iter = FacetIter::new(&bt, idx, dim, n);
                let mut removed_order = Vec::new();
                for (fi, v, k) in iter {
                    let fv: Vec<usize> = verts.iter().copied().filter(|&x| x != v).collect();
                    assert_eq!(fi, naive_rank(&fv), "facet index mismatch");
                    assert_eq!(k, verts.iter().position(|&x| x == v).unwrap());
                    removed_order.push(v);
                }
                let mut expected = verts.clone();
                expected.reverse();
                assert_eq!(
                    removed_order, expected,
                    "facets remove vertices high to low"
                );
            }
        }
    }

    #[test]
    fn facets_of_facets_cancel_with_signs() {
        // Signed del o del = 0 over the integers: for every simplex, the
        // (dim-2)-faces each appear twice with opposite signs (-1)^{k1+k2}.
        let n = 9;
        let bt = BinomialTable::new(n, 6, 2).unwrap();
        for dim in 2..=4 {
            for verts in combinations(n, dim + 1) {
                let idx = bt.rank(&verts);
                let mut sums = std::collections::HashMap::new();
                let mut counts = std::collections::HashMap::new();
                for (f, _, k1) in FacetIter::new(&bt, idx, dim, n) {
                    for (ff, _, k2) in FacetIter::new(&bt, f, dim - 1, n) {
                        let sign: i64 = if (k1 + k2) % 2 == 0 { 1 } else { -1 };
                        *sums.entry(ff).or_insert(0i64) += sign;
                        *counts.entry(ff).or_insert(0u32) += 1;
                    }
                }
                assert_eq!(counts.len(), (dim + 1) * dim / 2);
                assert!(counts.values().all(|&c| c == 2));
                assert!(
                    sums.values().all(|&s| s == 0),
                    "signed del o del != 0 at {verts:?}"
                );
            }
        }
    }

    // The general unrank body for every dimension above 1. `unrank` takes a
    // shortcut at dimension 1, so a test of that shortcut needs the search
    // it replaced.
    fn unrank_by_search(bt: &BinomialTable, mut idx: u64, dim: usize, n: usize) -> Vec<usize> {
        let mut out = Vec::new();
        let mut upper = n - 1;
        for k in (1..=dim + 1).rev() {
            let v = bt.max_vertex(idx, k, upper);
            idx -= bt.get(v, k);
            upper = v.saturating_sub(1);
            out.push(v);
        }
        out.reverse();
        out
    }

    #[test]
    fn the_remaining_edge_matches_the_full_search() {
        let n = 1031;
        let bt = BinomialTable::new(n, 6, 2).unwrap();
        let mut vertices = Vec::new();
        for dim in 0..6 {
            let count = bt.get(n, dim + 1);
            for v in dim + 1..=n {
                let boundary = bt.get(v, dim + 1);
                for idx in [boundary - 1, boundary.min(count - 1)] {
                    bt.unrank(idx, dim, n, &mut vertices);
                    assert_eq!(vertices, unrank_by_search(&bt, idx, dim, n));
                }
            }
        }
    }

    // Every edge index of every point count up to 128, against the search
    // and against the naive rank.
    #[test]
    fn unrank_edge_matches_the_search() {
        for n in 2..=128usize {
            let bt = BinomialTable::new(n, 2, 2).unwrap();
            for idx in 0..bt.get(n, 2) {
                let (lower, upper) = bt.unrank_edge(idx, n);
                assert_eq!(
                    vec![lower, upper],
                    unrank_by_search(&bt, idx, 1, n),
                    "n {n}, index {idx}"
                );
                assert_eq!(naive_rank(&[lower, upper]), idx, "n {n}, index {idx}");
            }
        }
    }

    // The same sweep at the size the engineering corpus reaches, which is
    // four and a half million edges. It runs in the release sweep alone.
    #[test]
    #[ignore = "exhaustive: 4.5 million edge indices"]
    fn unrank_edge_matches_the_search_at_three_thousand_points() {
        let n = 3000usize;
        let bt = BinomialTable::new(n, 2, 2).unwrap();
        let mut buf = Vec::new();
        for idx in 0..bt.get(n, 2) {
            bt.unrank(idx, 1, n, &mut buf);
            assert_eq!(buf, unrank_by_search(&bt, idx, 1, n), "index {idx}");
        }
    }

    proptest::proptest! {
        // Point counts past the exhaustive sweep, at an index the pick
        // places anywhere in the range.
        #[test]
        fn unrank_edge_matches_the_search_at_large_n(
            n in 2usize..100_000,
            pick in 0.0f64..1.0,
        ) {
            let bt = BinomialTable::new(n, 2, 2).unwrap();
            let pairs = bt.get(n, 2);
            let idx = ((pairs as f64 * pick) as u64).min(pairs - 1);
            let (lower, upper) = bt.unrank_edge(idx, n);
            proptest::prop_assert!(lower < upper && upper < n);
            proptest::prop_assert_eq!(vec![lower, upper], unrank_by_search(&bt, idx, 1, n));
            proptest::prop_assert_eq!(bt.get(upper, 2) + lower as u64, idx);
        }
    }

    #[test]
    fn overflow_is_an_error() {
        assert!(BinomialTable::new(100_000, 60, 2).is_err());
        assert!(BinomialTable::new(1000, 4, 2).is_ok());
    }

    fn choose4(n: u128) -> u128 {
        n * (n - 1) * (n - 2) * (n - 3) / 24
    }

    #[test]
    fn h2_limits_match_the_index_bits() {
        // Z/2 packs no coefficient. Z/3 reserves 2 bits and Z/32749
        // reserves 15, so their index limits are 2^62 - 1 and 2^49 - 1.
        for (modulus, limit, expected) in [
            (2u32, u128::from(u64::MAX), 145_056usize),
            (3, (1u128 << 62) - 1, 102_570),
            (32749, (1u128 << 49) - 1, 10_782),
        ] {
            assert_eq!(max_vertices(2, modulus).unwrap(), expected);
            assert!(choose4(expected as u128) <= limit);
            assert!(choose4(expected as u128 + 1) > limit);
        }
    }

    #[test]
    fn one_point_past_the_limit_is_an_error() {
        for (modulus, limit) in [(2u32, 145_056usize), (3, 102_570), (32749, 10_782)] {
            assert!(BinomialTable::new(limit, 4, modulus).is_ok());
            assert_eq!(
                BinomialTable::new(limit + 1, 4, modulus).err(),
                Some(Error::IndexOverflow {
                    n: limit + 1,
                    dim: 2,
                    modulus,
                    max_vertices: limit,
                })
            );
        }
    }

    #[test]
    fn huge_input_fails_before_allocation() {
        let error = BinomialTable::new(1_000_000_000, 4, 2).err();
        assert_eq!(
            error,
            Some(Error::IndexOverflow {
                n: 1_000_000_000,
                dim: 2,
                modulus: 2,
                max_vertices: 145_056,
            })
        );
        assert!(BinomialTable::new(usize::MAX - 1, 4, 3).is_err());
    }

    #[test]
    fn the_largest_intermediate_rank_must_fit_the_packed_entry() {
        use crate::field::{Coeffs, Fp};

        for (modulus, n) in [(2, 67), (3, 65), (32749, 52)] {
            assert_eq!(max_vertices(58, modulus).unwrap(), n);
            let table = BinomialTable::new(n, 60, modulus).unwrap();
            let vertices: Vec<_> = (n - n / 2..n).collect();
            let rank = table.rank(&vertices);
            assert_eq!(rank, naive_binomial(n, n / 2) - 1);
            if modulus != 2 {
                let field = Fp::new(u64::from(modulus));
                assert_eq!(field.index(field.pack(1.0, rank, 1)), rank);
            }
            assert!(matches!(
                BinomialTable::checked_len(n + 1, 60, modulus),
                Err(Error::IndexOverflow { max_vertices, .. }) if max_vertices == n
            ));
        }
    }

    #[test]
    fn capacity_shrinks_with_dimension_and_modulus() {
        let mut previous = usize::MAX;
        for max_dim in 0..8 {
            let capacity = max_vertices(max_dim, 2).unwrap();
            assert!(capacity < previous);
            assert!(max_vertices(max_dim, 32749).unwrap() < capacity);
            previous = capacity;
        }
    }

    #[test]
    fn invalid_arguments_are_input_errors() {
        assert!(matches!(max_vertices(2, 4), Err(Error::InvalidInput(_))));
        assert!(matches!(
            max_vertices(usize::MAX, 2),
            Err(Error::InvalidInput(_))
        ));
    }
}
