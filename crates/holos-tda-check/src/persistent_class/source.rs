use crate::ProofError;

use super::{PersistentSourceEdge, VerifiedPersistentClass};

impl VerifiedPersistentClass {
    /// Compare the entire labeled source with a Euclidean point cloud.
    ///
    /// Each row of `points` contains `dimensions` consecutive coordinates.
    /// Distances use scaled binary64 arithmetic in coordinate order. An
    /// infinite distance omits the edge. The result is the enclosing radius,
    /// the smallest maximum distance from a vertex.
    ///
    /// The comparison includes edges above the checked threshold. It binds
    /// the graph only. Different coordinates can give the same graph.
    ///
    /// # Errors
    ///
    /// The coordinates must be finite and the shape must match the vertex
    /// count. Every labeled edge must agree with the checked source.
    pub fn check_point_source(&self, points: &[f64], dimensions: usize) -> Result<f64, ProofError> {
        let n = self.vertex_count();
        if dimensions == 0 || n.checked_mul(dimensions) != Some(points.len()) {
            return Err(ProofError::new(
                "point shape differs from the checked source",
            ));
        }
        if points.iter().any(|x| !x.is_finite()) {
            return Err(ProofError::new("point coordinates must be finite"));
        }
        let mut source = self.source().iter();
        let mut maxima = vec![0.0f64; n];
        for (u, a) in points.chunks_exact(dimensions).enumerate() {
            let rest = &points[(u + 1) * dimensions..];
            for (i, b) in rest.chunks_exact(dimensions).enumerate() {
                let v = u + 1 + i;
                let w = distance(a, b);
                maxima[u] = maxima[u].max(w);
                maxima[v] = maxima[v].max(w);
                if w.is_finite() {
                    check_edge(source.next(), (u, v, w))?;
                }
            }
        }
        if source.next().is_some() {
            return Err(ProofError::new("extra edge in the checked source"));
        }
        Ok(maxima.into_iter().fold(f64::INFINITY, f64::min))
    }

    /// Compare the entire labeled source with a sparse graph.
    ///
    /// List each unordered pair once, in any order. The comparison
    /// includes isolated vertices and edges above the checked threshold.
    ///
    /// # Errors
    ///
    /// The vertex count, a pair, or a weight differs from the checked source.
    pub fn check_sparse_source(
        &self,
        n: usize,
        edges: &[(usize, usize, f64)],
    ) -> Result<(), ProofError> {
        if n != self.vertex_count() || edges.len() != self.source().len() {
            return Err(ProofError::new(
                "graph size differs from the checked source",
            ));
        }
        let mut sorted: Vec<_> = edges
            .iter()
            .map(|&(u, v, w)| (u.min(v), u.max(v), w))
            .collect();
        sorted.sort_unstable_by_key(|&(u, v, _)| (u, v));
        for (edge, expected) in self.source().iter().zip(sorted) {
            check_edge(Some(edge), expected)?;
        }
        Ok(())
    }
}

fn check_edge(
    edge: Option<&PersistentSourceEdge>,
    (u, v, w): (usize, usize, f64),
) -> Result<(), ProofError> {
    if edge.is_some_and(|e| (e.u(), e.v(), e.value()) == (u, v, w)) {
        return Ok(());
    }
    Err(ProofError::new(format!(
        "edge ({u}, {v}) differs from the checked source"
    )))
}

fn distance(a: &[f64], b: &[f64]) -> f64 {
    let mut scale = 0.0f64;
    for i in 0..a.len() {
        scale = scale.max((a[i] - b[i]).abs());
    }
    if scale == 0.0 || scale.is_infinite() {
        return scale;
    }
    let mut sum = 0.0;
    for i in 0..a.len() {
        let x = (a[i] - b[i]) / scale;
        sum += x * x;
    }
    scale * sum.sqrt()
}

#[cfg(test)]
mod tests {
    use super::distance;

    #[test]
    fn scaled_distance_preserves_small_and_large_edges() {
        for x in [f64::from_bits(1), 1e-300, 1e300, f64::MAX] {
            assert_eq!(distance(&[0.0, 0.0], &[x, 0.0]), x);
        }
        assert_eq!(distance(&[f64::MAX], &[-f64::MAX]), f64::INFINITY);
        assert_eq!(distance(&[-0.0], &[0.0]), 0.0);
    }
}
