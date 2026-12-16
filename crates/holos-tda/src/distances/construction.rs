use std::borrow::Cow;

use rayon::prelude::*;

use super::matrix::{DistanceMatrix, LowerTriangle};
use super::sparse::{SparseDistanceMatrix, validate_sparse_size};
use crate::budget::{self, Region};
use crate::{Error, Result};

/// The pairs of `n` points, `C(n, 2)`, wide enough not to overflow.
pub(crate) fn pair_count(n: usize) -> u128 {
    let n = n as u128;
    n * n.saturating_sub(1) / 2
}

pub(crate) fn condensed_size(m: usize) -> Result<usize> {
    // A triangular count has 8m + 1 = (2n - 1)^2. The count can exceed a dense allocation.
    let discriminant = 8 * m as u128 + 1;
    let root = discriminant.isqrt();
    if root * root != discriminant {
        return Err(Error::InvalidInput(format!(
            "condensed length {m} is not n(n-1)/2 for any n"
        )));
    }
    Ok(root.div_ceil(2) as usize)
}

pub(crate) fn validate_condensed(values: &mut [f64], index: impl Fn(usize) -> usize) -> Result<()> {
    for (i, d) in values.iter_mut().enumerate() {
        if d.is_nan() {
            return Err(Error::InvalidDistance(format!(
                "NaN at condensed index {}",
                index(i)
            )));
        }
        if *d < 0.0 {
            return Err(Error::InvalidDistance(format!(
                "negative entry {d} at condensed index {}",
                index(i)
            )));
        }
        if *d == 0.0 {
            *d = 0.0;
        }
    }
    Ok(())
}

impl DistanceMatrix {
    /// Euclidean distances of a row-major flat point cloud with `dimensions`
    /// coordinates per point. Coordinates must be finite.
    pub fn from_flat_points(points: &[f64], dimensions: usize) -> Result<Self> {
        Self::from_cloud(&FlatPoints::borrow(points, dimensions)?, 1)
    }

    /// Euclidean distances from row `index` to every row in a flat point cloud.
    ///
    /// Like [`Self::from_flat_points`], this takes finite coordinates in row
    /// order. It computes only the requested row.
    pub fn euclidean_row(points: &[f64], dimensions: usize, index: usize) -> Result<Vec<f64>> {
        let n = FlatPoints::borrow(points, dimensions)?.len();
        if index >= n {
            return Err(Error::InvalidInput(format!(
                "point index {index} is out of range for {n} points"
            )));
        }
        let source = point_slice(points, dimensions, index);
        Ok(points
            .chunks_exact(dimensions)
            .map(|point| euclidean(source, point))
            .collect())
    }

    /// Euclidean distances of a point cloud. Coordinates must be finite.
    pub fn from_points(points: &[Vec<f64>]) -> Result<Self> {
        Self::from_cloud(&FlatPoints::flatten(points)?, 1)
    }

    pub(crate) fn from_cloud(cloud: &FlatPoints<'_>, threads: usize) -> Result<Self> {
        let n = cloud.len();
        let pairs = usize::try_from(pair_count(n)).unwrap_or(usize::MAX);
        if pairs > isize::MAX as usize / size_of::<f64>() {
            return Err(Error::InvalidInput(
                "too many points for a dense distance matrix".into(),
            ));
        }
        let points = cloud.data();
        let dimensions = cloud.dimensions();
        let fill = |row: &mut [f64]| {
            // Row i has exactly i entries below the diagonal.
            let source = point_slice(points, dimensions, row.len());
            for (j, slot) in row.iter_mut().enumerate() {
                *slot = euclidean(source, point_slice(points, dimensions, j));
            }
        };
        let mut data = vec![0.0; pairs];
        let mut rest = data.as_mut_slice();
        let rows = (1..n).map(|i| {
            let (row, tail) = std::mem::take(&mut rest).split_at_mut(i);
            rest = tail;
            row
        });
        let workers = budget::workers(Region::Distances, pairs, threads);
        if workers > 1 {
            let rows: Vec<_> = rows.collect();
            budget::thread_pool(workers)?.install(|| rows.into_par_iter().for_each(fill));
        } else {
            rows.for_each(fill);
        }
        Ok(Self {
            n,
            data,
            square: false,
        })
    }

    /// Build from the condensed lower triangle, row by row: d(1,0), d(2,0),
    /// d(2,1), d(3,0), and so on. An empty vector means one point (n = 1).
    /// The point cloud constructors also support empty spaces (n = 0).
    pub fn from_condensed(mut condensed: Vec<f64>) -> Result<Self> {
        let n = condensed_size(condensed.len())?;
        validate_condensed(&mut condensed, |i| i)?;
        Ok(Self {
            n,
            data: condensed,
            square: false,
        })
    }

    /// Build a sparse graph of the finite distances at or below `threshold`.
    ///
    /// The graph keeps all vertices and their labels, including isolates.
    /// To bind every finite edge in a [`crate::PersistentClassArtifact`],
    /// pass `f64::INFINITY` here. Set the selection threshold in
    /// [`crate::RipsParams`].
    ///
    /// Returns an error if `threshold` is negative or NaN, or if the vertex
    /// count exceeds `u32::MAX`.
    ///
    /// ```
    /// use holos_tda::DistanceMatrix;
    ///
    /// let distances = DistanceMatrix::from_condensed(vec![1.0, f64::INFINITY, 2.0])?;
    /// let graph = distances.to_sparse_at(1.0)?;
    /// assert_eq!(graph.len(), 3);
    /// assert_eq!(graph.num_edges(), 1);
    /// assert_eq!(distances.to_sparse_at(f64::INFINITY)?.num_edges(), 2);
    /// # Ok::<(), holos_tda::Error>(())
    /// ```
    pub fn to_sparse_at(&self, threshold: f64) -> Result<SparseDistanceMatrix> {
        self.graph_at(threshold)
    }
}

pub(crate) fn validate_graph_params(points: usize, threshold: f64) -> Result<()> {
    if threshold.is_nan() || threshold < 0.0 {
        return Err(Error::InvalidInput(format!(
            "threshold must be non-negative, got {threshold}"
        )));
    }
    validate_sparse_size(points)
}

/// Validated rows. Nested input retains its row count even for zero-width points.
pub(crate) struct FlatPoints<'a> {
    data: Cow<'a, [f64]>,
    n: usize,
    dimensions: usize,
}

impl<'a> FlatPoints<'a> {
    pub(crate) fn borrow(points: &'a [f64], dimensions: usize) -> Result<Self> {
        Self::from_data(Cow::Borrowed(points), dimensions)
    }

    pub(crate) fn from_data(points: Cow<'a, [f64]>, dimensions: usize) -> Result<Self> {
        if points.iter().any(|coordinate| !coordinate.is_finite()) {
            return Err(Error::InvalidInput("non-finite coordinate".into()));
        }
        if !points.is_empty() && (dimensions == 0 || points.len() % dimensions != 0) {
            return Err(Error::InvalidInput(format!(
                "flat point buffer length {} is not a multiple of dimension {dimensions}",
                points.len()
            )));
        }
        Ok(Self {
            n: points.len().checked_div(dimensions).unwrap_or(0),
            data: points,
            dimensions,
        })
    }

    pub(crate) fn flatten(points: &[Vec<f64>]) -> Result<Self> {
        let dimensions = validate_points(points)?;
        let mut flat = Vec::with_capacity(points.len().saturating_mul(dimensions));
        for point in points {
            flat.extend_from_slice(point);
        }
        Ok(Self {
            data: Cow::Owned(flat),
            n: points.len(),
            dimensions,
        })
    }

    pub(crate) fn len(&self) -> usize {
        self.n
    }
    pub(crate) fn dimensions(&self) -> usize {
        self.dimensions
    }
    pub(crate) fn data(&self) -> &[f64] {
        &self.data
    }
}

#[inline]
pub(crate) fn point_slice(points: &[f64], dimensions: usize, index: usize) -> &[f64] {
    let start = index * dimensions;
    &points[start..start + dimensions]
}

fn validate_points(points: &[Vec<f64>]) -> Result<usize> {
    let dimensions = points.first().map_or(0, Vec::len);
    if let Some(point) = points.iter().find(|point| point.len() != dimensions) {
        return Err(Error::InvalidInput(format!(
            "inconsistent point dimensions: {} vs {}",
            dimensions,
            point.len()
        )));
    }
    if points
        .iter()
        .flatten()
        .any(|coordinate| !coordinate.is_finite())
    {
        return Err(Error::InvalidInput("non-finite coordinate".into()));
    }
    Ok(dimensions)
}

/// Scale by the largest coordinate difference before squaring.
/// An overflowing difference or final product gives positive infinity.
pub(crate) fn euclidean(a: &[f64], b: &[f64]) -> f64 {
    let m = a
        .iter()
        .zip(b)
        .map(|(x, y)| (x - y).abs())
        .fold(0.0f64, f64::max);
    if m == 0.0 {
        return 0.0;
    }
    if m.is_infinite() {
        return f64::INFINITY;
    }
    let s: f64 = a
        .iter()
        .zip(b)
        .map(|(x, y)| {
            let r = (x - y) / m;
            r * r
        })
        .sum();
    m * s.sqrt()
}
