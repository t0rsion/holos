use crate::distances::{FlatPoints, euclidean, pair_count, point_slice};
use crate::{CertificateError, CertificateLimits, DistanceMatrix, SparseDistanceMatrix};

use super::PersistentClassArtifact;
use super::build::validate_source_limits;

impl PersistentClassArtifact {
    /// Check the source counts and return a lower bound on the class artifact size in bytes.
    ///
    /// Count isolated vertices and all distinct finite edges, even above the cutoff.
    /// Set `has_threshold` for any stored threshold, including positive infinity.
    /// A class needs at least one cycle term and one cocycle term. Further terms and
    /// a finite death add bytes. Triangle and term limits
    /// still apply during construction.
    pub fn check_source_size(
        vertices: usize,
        edges: usize,
        has_threshold: bool,
        limits: CertificateLimits,
    ) -> Result<usize, CertificateError> {
        validate_source_limits(vertices, edges, limits)?;
        let minimum = super::wire::encoded_len(edges, has_threshold, 2, false, 0)?;
        super::wire::check_bytes(minimum, limits)
    }

    /// Build a sparse proof source from finite, undirected edges.
    ///
    /// Repeated pairs with equal weights count once. When the raw rows exceed
    /// a limit, the check sorts and compacts them before allocating neighbors.
    pub fn sparse_source(
        vertices: usize,
        mut triplets: Vec<crate::io::Triplet>,
        has_threshold: bool,
        limits: CertificateLimits,
    ) -> crate::Result<SparseDistanceMatrix> {
        Self::check_source_size(vertices, 0, has_threshold, limits)?;
        if Self::check_source_size(vertices, triplets.len(), has_threshold, limits).is_err() {
            compact_triplets(vertices, &mut triplets)?;
            Self::check_source_size(vertices, triplets.len(), has_threshold, limits)?;
        }
        SparseDistanceMatrix::from_triplets(vertices, &triplets)
    }

    /// Build the full weighted source from a row-major point cloud.
    ///
    /// The source size check precedes quadratic storage. Infinite distances
    /// from arithmetic overflow count as absent pairs. See [`Self::check_source_size`].
    pub fn point_source(
        points: &[f64],
        dimensions: usize,
        threads: usize,
        has_threshold: bool,
        limits: CertificateLimits,
    ) -> crate::Result<SparseDistanceMatrix> {
        let cloud = FlatPoints::borrow(points, dimensions)?;
        let n = cloud.len();
        let base = Self::check_source_size(n, 0, has_threshold, limits)?;
        let size_error = match Self::check_source_size(n, pairs(n), has_threshold, limits) {
            Ok(_) => {
                return DistanceMatrix::from_cloud(&cloud, threads)?.to_sparse_at(f64::INFINITY);
            }
            Err(error) => error,
        };
        // Scaled Euclidean distance is at most the largest difference times
        // the square root of the dimension. This bound leaves ample room for
        // rounding even at the largest addressable dimension.
        if points.iter().all(|x| x.abs() <= f64::MAX.sqrt()) {
            return Err(size_error.into());
        }
        let edges = (1..n).flat_map(|i| {
            let a = point_slice(points, dimensions, i);
            (0..i).filter_map(move |j| {
                let distance = euclidean(a, point_slice(points, dimensions, j));
                distance.is_finite().then_some((i, j, distance))
            })
        });
        let by_size = (limits.max_bytes - base) / super::wire::SOURCE_EDGE_BYTES;
        let cap = limits.max_edges.min(by_size);
        if edges.clone().take(cap + 1).count() > cap {
            return Err(CertificateError::new(format!(
                "the proof source has more than {cap} finite edges at the specified limits"
            ))
            .into());
        }
        SparseDistanceMatrix::from_triplet_iter(n, edges)
    }

    /// Build the full weighted source after checking the finite edge count.
    ///
    /// The threshold affects the byte bound only. The source includes every
    /// finite edge. See [`Self::check_source_size`].
    pub fn distance_source(
        matrix: &DistanceMatrix,
        has_threshold: bool,
        limits: CertificateLimits,
    ) -> crate::Result<SparseDistanceMatrix> {
        let n = matrix.len();
        Self::check_source_size(n, 0, has_threshold, limits)?;
        if Self::check_source_size(n, pairs(n), has_threshold, limits).is_err() {
            Self::check_source_size(
                n,
                matrix.count_edges_at(f64::INFINITY),
                has_threshold,
                limits,
            )?;
        }
        matrix.to_sparse_at(f64::INFINITY)
    }
}

fn compact_triplets(n: usize, rows: &mut Vec<crate::io::Triplet>) -> crate::Result<()> {
    for (index, (i, j, weight)) in rows.iter_mut().enumerate() {
        crate::distances::validate_triplet(index, *i, *j, *weight, n)?;
        if i > j {
            std::mem::swap(i, j);
        }
    }
    rows.sort_unstable_by(|&(i, j, w), &(a, b, d)| {
        (i, j).cmp(&(a, b)).then_with(|| w.total_cmp(&d))
    });
    rows.dedup();
    for pair in rows.windows(2) {
        let (i, j, value) = pair[0];
        let (a, b, other) = pair[1];
        if (i, j) == (a, b) {
            return Err(crate::Error::InvalidInput(format!(
                "conflicting distances for pair ({i}, {j}): {value} vs {other}"
            )));
        }
    }
    Ok(())
}

fn pairs(vertices: usize) -> usize {
    usize::try_from(pair_count(vertices)).unwrap_or(usize::MAX)
}
