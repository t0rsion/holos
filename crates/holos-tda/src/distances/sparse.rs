use std::sync::Arc;

use crate::{Error, Result};

/// Sparse dissimilarities: only listed pairs have finite distance. An
/// unlisted pair is an absent edge (+inf). No metric assumptions, same
/// entry rules as [`super::DistanceMatrix`].
///
/// The neighbor lists live in one compressed block: an offset for each
/// vertex, then the neighbor vertices as `u32` and their distances in two
/// arrays of the same length. A list is sorted by neighbor vertex. The
/// cofacet merge then walks four bytes an entry and reads a distance only
/// where two lists meet. Clones share the immutable neighbor lists.
#[derive(Debug, Clone)]
pub struct SparseDistanceMatrix {
    pub(super) n: usize,
    /// The largest stored distance, or 0 when no pair is stored.
    pub(super) max_distance: f64,
    rows: Arc<NeighborStorage>,
}

#[derive(Debug)]
struct NeighborStorage {
    /// Where each vertex's neighbor list starts, plus the total at the end.
    /// Length `n + 1`.
    offsets: Vec<usize>,
    /// Neighbor vertices, per vertex ascending. `from_triplets` rejects an
    /// `n` above `u32::MAX`, so a vertex fits in a `u32`.
    indices: Vec<u32>,
    /// The distance to the neighbor at the same position in `indices`.
    values: Vec<f64>,
}

impl SparseDistanceMatrix {
    /// Build from unique lower-triangle edges in row and column order.
    /// `edges` gives the same sequence on both passes.
    pub(super) fn from_sorted_lower_edges<I>(n: usize, edges: impl Fn() -> I) -> Result<Self>
    where
        I: Iterator<Item = (usize, usize, f64)>,
    {
        debug_assert!(u32::try_from(n).is_ok());
        let mut offsets = vec![0usize; n + 1];
        for (i, j, _) in edges() {
            debug_assert!(j < i && i < n);
            offsets[i] += 1;
            offsets[j] += 1;
        }
        offsets_from_degrees(&mut offsets)?;
        let (indices, values, max_distance) = fill_neighbor_storage(edges(), &offsets)?;
        // Each row adds the lower neighbors of its vertex before later rows
        // add higher neighbors in ascending order.
        debug_assert!(
            offsets
                .windows(2)
                .all(|span| indices[span[0]..span[1]].is_sorted_by(|a, b| a < b))
        );
        Ok(Self {
            n,
            rows: Arc::new(NeighborStorage {
                offsets,
                indices,
                values,
            }),
            max_distance,
        })
    }

    /// Build from `(i, j, d)` triplets over `n` points. A repeated unordered
    /// pair must carry an identical distance. Entries must be finite and
    /// non-negative. Omit a pair to make it absent. `n` must be at or below
    /// `u32::MAX`.
    pub fn from_triplets(n: usize, triplets: &[(usize, usize, f64)]) -> Result<Self> {
        Self::from_triplet_iter(n, triplets.iter().copied())
    }

    /// Build from a cloneable iterator with the rules of [`Self::from_triplets`].
    ///
    /// A clone counts the entries at each vertex. The original iterator
    /// supplies the edges and distances. Both passes check each triplet
    /// and must agree on the degree of each vertex. Only the second pass
    /// checks for conflicting distances on repeated pairs.
    ///
    /// For a vector, pass `edges.iter().copied()`. Cloning
    /// `edges.into_iter()` copies the remaining edges.
    pub fn from_triplet_iter(
        n: usize,
        triplets: impl Iterator<Item = (usize, usize, f64)> + Clone,
    ) -> Result<Self> {
        validate_sparse_size(n)?;
        let mut offsets = vec![0usize; n + 1];
        for (index, (i, j, distance)) in triplets.clone().enumerate() {
            validate_triplet(index, i, j, distance, n)?;
            // Each triplet needs two distance slots before compaction.
            if index == isize::MAX as usize / size_of::<[f64; 2]>() {
                return Err(Error::InvalidInput("too many sparse triplets".into()));
            }
            offsets[i] += 1;
            offsets[j] += 1;
        }
        offsets_from_degrees(&mut offsets)?;
        let (mut indices, mut values, max_distance) = fill_neighbor_storage(triplets, &offsets)?;
        let write = compact_neighbor_storage(n, &mut offsets, &mut indices, &mut values)?;
        offsets[n] = write;
        indices.truncate(write);
        values.truncate(write);
        if write < indices.capacity() / 2 {
            indices.shrink_to_fit();
            values.shrink_to_fit();
        }

        Ok(Self {
            n,
            rows: Arc::new(NeighborStorage {
                offsets,
                indices,
                values,
            }),
            max_distance,
        })
    }

    pub(super) fn neighbor_storage(&self) -> (&[u32], &[f64]) {
        (&self.rows.indices, &self.rows.values)
    }

    /// Number of points.
    pub fn len(&self) -> usize {
        self.n
    }

    /// True when there are no points.
    pub fn is_empty(&self) -> bool {
        self.n == 0
    }

    /// Number of stored edges.
    pub fn num_edges(&self) -> usize {
        self.rows.indices.len() / 2
    }

    /// The minimum row maximum, with missing pairs at positive infinity.
    ///
    /// Only a vertex adjacent to every other vertex can give a finite radius.
    /// Empty and singleton matrices have radius zero.
    pub fn enclosing_radius(&self) -> f64 {
        if self.n < 2 {
            return 0.0;
        }
        (0..self.n)
            .filter(|&v| self.degree(v) == self.n - 1)
            .map(|v| {
                let (start, end) = self.span(v);
                self.rows.values[start..end]
                    .iter()
                    .copied()
                    .fold(0.0, f64::max)
            })
            .fold(f64::INFINITY, f64::min)
    }

    /// Where vertex `v`'s neighbor list sits in `indices` and `values`.
    #[inline]
    pub(super) fn span(&self, v: usize) -> (usize, usize) {
        (self.rows.offsets[v], self.rows.offsets[v + 1])
    }

    /// How many neighbors vertex `v` has.
    #[inline]
    pub(super) fn degree(&self, v: usize) -> usize {
        self.rows.offsets[v + 1] - self.rows.offsets[v]
    }

    /// Distance between `i` and `j`; +inf when the pair is not listed.
    #[inline]
    pub fn get(&self, i: usize, j: usize) -> f64 {
        debug_assert!(i < self.n && j < self.n);
        if i == j {
            return 0.0;
        }
        let (start, end) = self.span(i);
        match self.rows.indices[start..end].binary_search(&(j as u32)) {
            Ok(pos) => self.rows.values[start + pos],
            Err(_) => f64::INFINITY,
        }
    }

    /// Visit the neighbors of `u` in ascending vertex order.
    pub(crate) fn neighbors(&self, u: usize) -> impl Iterator<Item = (usize, f64)> + '_ {
        let (start, end) = self.span(u);
        self.rows.indices[start..end]
            .iter()
            .zip(&self.rows.values[start..end])
            .map(|(&v, &d)| (v as usize, d))
    }

    /// Visit every stored edge once, as `(u, v, value)` with `u < v`, in
    /// ascending `u` then `v` order.
    pub fn edges(&self) -> impl Iterator<Item = (usize, usize, f64)> + '_ {
        (0..self.n).flat_map(move |u| {
            self.neighbors(u)
                .filter(move |&(v, _)| u < v)
                .map(move |(v, d)| (u, v, d))
        })
    }
}

pub(super) fn validate_sparse_size(n: usize) -> Result<()> {
    if n > u32::MAX as usize {
        return Err(Error::InvalidInput(format!(
            "sparse matrix holds at most {} points, got {n}",
            u32::MAX
        )));
    }
    if n >= isize::MAX as usize / size_of::<usize>() {
        return Err(Error::InvalidInput("too many sparse matrix offsets".into()));
    }
    Ok(())
}

pub(crate) fn validate_triplet(
    index: usize,
    i: usize,
    j: usize,
    distance: f64,
    n: usize,
) -> Result<()> {
    if i >= n || j >= n {
        return Err(Error::InvalidInput(format!(
            "triplet {index}: vertex out of range ({i}, {j}) for n = {n}"
        )));
    }
    if i == j {
        return Err(Error::InvalidInput(format!(
            "triplet {index}: self-distance for vertex {i}"
        )));
    }
    if !distance.is_finite() || distance < 0.0 {
        return Err(Error::InvalidDistance(format!(
            "triplet {index}: distance must be finite and non-negative, got {distance}"
        )));
    }
    Ok(())
}

/// Replace each degree with the sum of the preceding degrees. The final
/// slot starts at zero and becomes the total neighbor count.
fn offsets_from_degrees(degrees: &mut [usize]) -> Result<()> {
    let mut total = 0usize;
    for degree in degrees {
        let end = total
            .checked_add(*degree)
            .ok_or_else(|| Error::InvalidInput("sparse edge storage overflows usize".into()))?;
        *degree = total;
        total = end;
    }
    Ok(())
}

fn fill_neighbor_storage(
    edges: impl Iterator<Item = (usize, usize, f64)>,
    offsets: &[usize],
) -> Result<(Vec<u32>, Vec<f64>, f64)> {
    let (&total, starts) = offsets.split_last().expect("offsets include the total");
    let mut indices = vec![0u32; total];
    let mut values = vec![0.0f64; total];
    let mut cursor = starts.to_vec();
    let mut max_distance = 0.0f64;
    // A cloned iterator can share mutable state with the original.
    let changed = || Error::InvalidInput("vertex degrees changed between triplet passes".into());
    for (index, (i, j, distance)) in edges.enumerate() {
        validate_triplet(index, i, j, distance, starts.len())?;
        let distance = if distance == 0.0 { 0.0 } else { distance };
        max_distance = max_distance.max(distance);
        for (u, v) in [(i, j), (j, i)] {
            if cursor[u] == offsets[u + 1] {
                return Err(changed());
            }
            indices[cursor[u]] = v as u32;
            values[cursor[u]] = distance;
            cursor[u] += 1;
        }
    }
    if cursor != offsets[1..] {
        return Err(changed());
    }
    Ok((indices, values, max_distance))
}

fn compact_neighbor_storage(
    n: usize,
    offsets: &mut [usize],
    indices: &mut [u32],
    values: &mut [f64],
) -> Result<usize> {
    let mut list = Vec::new();
    let mut write = 0usize;
    for vertex in 0..n {
        let (start, end) = (offsets[vertex], offsets[vertex + 1]);
        offsets[vertex] = write;
        if indices[start..end].is_sorted_by(|a, b| a < b) {
            copy_sorted_neighbors(start, end, write, indices, values);
            write += end - start;
        } else {
            write = sort_and_copy_neighbors(vertex, start, end, write, indices, values, &mut list)?;
        }
    }
    Ok(write)
}

fn copy_sorted_neighbors(
    start: usize,
    end: usize,
    write: usize,
    indices: &mut [u32],
    values: &mut [f64],
) {
    if start != write {
        indices.copy_within(start..end, write);
        values.copy_within(start..end, write);
    }
}

fn sort_and_copy_neighbors(
    vertex: usize,
    start: usize,
    end: usize,
    mut write: usize,
    indices: &mut [u32],
    values: &mut [f64],
    list: &mut Vec<(u32, f64)>,
) -> Result<usize> {
    list.clear();
    list.extend(
        indices[start..end]
            .iter()
            .zip(&values[start..end])
            .map(|(&neighbor, &distance)| (neighbor, distance)),
    );
    list.sort_unstable_by(|left, right| left.0.cmp(&right.0).then(left.1.total_cmp(&right.1)));
    for group in list.chunk_by(|left, right| left.0 == right.0) {
        let (neighbor, distance) = group[0];
        if let Some(&(_, other)) = group[1..].iter().find(|&&(_, d)| d != distance) {
            return Err(Error::InvalidInput(format!(
                "conflicting distances for pair ({vertex}, {neighbor}): {distance} vs {other}"
            )));
        }
        indices[write] = neighbor;
        values[write] = distance;
        write += 1;
    }
    Ok(write)
}
