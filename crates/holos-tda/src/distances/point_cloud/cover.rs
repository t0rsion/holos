use super::{
    FlatPoints, KdNode, SparseDistanceMatrix, coordinate_bounds, euclidean, kd_row, kd_tree,
    threshold_matrix, validate_graph_params, visit_kd,
};
use crate::Result;

const MAX_DIMENSIONS: usize = 3;

impl FlatPoints<'_> {
    /// Build a graph where two shorter links replace each later finite edge.
    /// Check H1 at the returned radius before accepting the diagram.
    pub(crate) fn h1_prefix(
        &self,
        mut edges: usize,
        mut graph_visits: usize,
    ) -> Result<Option<(SparseDistanceMatrix, f64)>> {
        let n = self.len();
        let dimensions = self.dimensions();
        if n == 0 || !(1..=MAX_DIMENSIONS).contains(&dimensions) {
            return Ok(None);
        }
        validate_graph_params(n, f64::MAX)?;
        let nodes = kd_tree(self.data(), n, dimensions);
        let Some(radius) = cover_radius(self, &nodes) else {
            return Ok(None);
        };
        let mut rows = Vec::with_capacity(n);
        for i in 0..n {
            // A query visits at most n nodes and retains at most i neighbors.
            if i > edges || graph_visits < n {
                return Ok(None);
            }
            let (row, visited) = kd_row(&nodes, self.data(), dimensions, i, radius);
            edges -= row.edges.len();
            graph_visits -= visited;
            rows.push(row);
        }
        drop(nodes);
        Ok(Some((threshold_matrix(&rows)?, radius)))
    }
}

// For p <= 3 the scaled norm differs from the real norm D by at most
// 0.001 D plus one least subnormal, provided the result is finite.
// With e = 2^-52, each finite difference has relative error at most e.
// Normalization and summation cost at most (3p + p*p)e in a sum of at
// least one. The square root and final product fit the same loose bound.
// No operation overflows for D <= 0.99 f64::MAX.
//
// Every real midpoint lies in the box. At normal radius r the test puts
// a sample or a box corner within 0.486 r of that midpoint. Every box
// corner is at least D/2 away since both endpoints lie on the same side
// of the corner on each axis. A finite edge d > r has 0.998 d < D < 1.002 d.
// The candidate for its midpoint must be a sample. Each real link has
// length at most D/2 + 0.486 r < 0.987 d, so each computed link is below d.
fn cover_radius(cloud: &FlatPoints<'_>, nodes: &[KdNode]) -> Option<f64> {
    let dimensions = cloud.dimensions();
    let mut bounds = [(0.0, 0.0); MAX_DIMENSIONS];
    for (axis, range) in bounds[..dimensions].iter_mut().enumerate() {
        *range = coordinate_bounds(cloud.data(), dimensions, nodes, axis);
    }
    // A large fraction of the box width usually gives a dense graph.
    let span = bounds.iter().map(|&(lo, hi)| hi - lo).fold(0.0, f64::max);
    let threshold = span / 4.0;
    let mut cell = bounds;
    let mut cover = Cover {
        points: cloud.data(),
        nodes,
        bounds: &bounds[..dimensions],
        threshold,
        radius: f64::MIN_POSITIVE,
        visits: nodes.len().saturating_mul(512),
    };
    cover.refine(&mut cell[..dimensions], &cloud.data()[..dimensions], 64)?;
    (cover.radius < threshold).then_some(cover.radius)
}

struct Cover<'a> {
    points: &'a [f64],
    nodes: &'a [KdNode],
    bounds: &'a [(f64, f64)],
    threshold: f64,
    radius: f64,
    visits: usize,
}

impl Cover<'_> {
    fn refine(&mut self, cell: &mut [(f64, f64)], hint: &[f64], depth: u8) -> Option<()> {
        if self.covers(hint, cell) {
            return Some(());
        }
        let mut center = [0.0; MAX_DIMENSIONS];
        let mut candidate = [0.0; MAX_DIMENSIONS];
        for (i, &(lo, hi)) in cell.iter().enumerate() {
            center[i] = lo.midpoint(hi);
        }
        let candidate = &mut candidate[..cell.len()];
        self.choose(&center[..cell.len()], candidate)?;
        if self.covers(candidate, cell) {
            return Some(());
        }
        self.split(cell, candidate, depth)
    }

    fn split(&mut self, cell: &mut [(f64, f64)], candidate: &[f64], depth: u8) -> Option<()> {
        let depth = depth.checked_sub(1)?;
        let mut axis = 0;
        for (i, &(lo, hi)) in cell.iter().enumerate().skip(1) {
            if hi - lo > cell[axis].1 - cell[axis].0 {
                axis = i;
            }
        }
        let (lo, hi) = cell[axis];
        let cut = lo.midpoint(hi);
        if cut <= lo || cut >= hi {
            return None;
        }
        // Both closed halves need checking, even when one holds no samples.
        cell[axis] = (lo, cut);
        self.refine(cell, candidate, depth)?;
        cell[axis] = (cut, hi);
        self.refine(cell, candidate, depth)?;
        cell[axis] = (lo, hi);
        Some(())
    }

    fn choose(&mut self, center: &[f64], candidate: &mut [f64]) -> Option<()> {
        if self.visits < self.nodes.len() {
            return None;
        }
        // Only corners of the original box can rule out a late midpoint.
        for (i, &(a, b)) in self.bounds.iter().enumerate() {
            candidate[i] = if center[i] - a < b - center[i] { a } else { b };
        }
        let mut best = euclidean(center, candidate);
        self.visits -= visit_kd(self.nodes, self.points, center, &mut |_, pivot, gap| {
            if gap >= best {
                return false;
            }
            let distance = euclidean(center, pivot);
            if distance < best {
                best = distance;
                candidate.copy_from_slice(pivot);
            }
            gap < best
        });
        // A larger radius preserves every corner check that already passed.
        self.radius = self.radius.max(best * 2.5);
        (self.radius < self.threshold).then_some(())
    }

    fn covers(&self, candidate: &[f64], cell: &[(f64, f64)]) -> bool {
        let mut corner = [0.0; MAX_DIMENSIONS];
        for (i, (&x, &(lo, hi))) in candidate.iter().zip(cell).enumerate() {
            // Tied rounded differences give the same norm at either corner.
            corner[i] = if (x - lo).abs() > (x - hi).abs() {
                lo
            } else {
                hi
            };
        }
        euclidean(candidate, &corner[..cell.len()]) <= self.radius * (31.0 / 64.0)
    }
}

#[cfg(test)]
mod tests;
