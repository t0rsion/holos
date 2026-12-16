use std::ops::ControlFlow;

use crate::distances::Distances;
use crate::field::Coeffs;
use crate::simplex::Simplex;

use super::{ApparentPair, Engine, PairScratch, Pairing};

impl<'a, C: Coeffs + Sync, D: Distances + Sync> Engine<'a, C, D> {
    /// Find the highest vertex position whose removal preserves the diameter.
    fn equal_facet_position(&self, vertices: &[usize], diameter: f64) -> Option<usize> {
        if vertices.len() < 2 {
            return None;
        }
        let top = vertices.len() - 1;
        if diameter == 0.0 {
            return Some(top);
        }
        if top < 2 {
            return None;
        }
        for (q, &v) in vertices[..top].iter().enumerate().skip(1) {
            if vertices[..q]
                .iter()
                .any(|&u| self.dist.get(u, v) == diameter)
            {
                return Some(top);
            }
        }
        // Every longest edge meets the highest vertex. If none avoids the
        // second highest, the edge joining those two is the unique maximum.
        if vertices[..top - 1]
            .iter()
            .any(|&u| self.dist.get(u, vertices[top]) == diameter)
        {
            Some(top - 1)
        } else {
            Some(top - 2)
        }
    }

    /// Return the first facet of equal diameter, its sign position, and the omitted vertex.
    pub(super) fn zero_pivot_facet_with(
        &self,
        vertices: &[usize],
        simplex: Simplex,
        facet_verts: &mut Vec<usize>,
    ) -> Option<(Simplex, usize, usize)> {
        let diameter = simplex.diameter;
        let k = self.equal_facet_position(vertices, diameter)?;
        // Only vertices above the omission change their binomial order.
        let mut below = simplex.index - self.bt.get(vertices[k], k + 1);
        let mut above = 0;
        for (i, &v) in vertices.iter().enumerate().skip(k + 1) {
            below -= self.bt.get(v, i + 1);
            above += self.bt.get(v, i);
        }
        let index = below + above;
        facet_verts.clear();
        facet_verts.extend_from_slice(&vertices[..k]);
        facet_verts.extend_from_slice(&vertices[k + 1..]);
        Some((Simplex { diameter, index }, k, vertices[k]))
    }

    /// Return the first cofacet in descending index order with the same
    /// diameter, its enumerator position k, and the vertex it adds.
    ///
    /// No cofacet has a diameter below its simplex's, so a cofacet at or
    /// below that bound carries exactly that diameter. The bounded
    /// enumerator reports those and no others, and it drops a wider cofacet
    /// at the first distance that proves it wider.
    pub(super) fn zero_pivot_cofacet_with(
        &self,
        vertices: &[usize],
        simplex: Simplex,
        dim: usize,
    ) -> Option<(Simplex, usize, usize)> {
        self.cofacets(simplex, vertices, dim, simplex.diameter, |cf| {
            ControlFlow::Break((
                Simplex {
                    diameter: cf.diameter,
                    index: cf.index,
                },
                cf.k,
                cf.vertex,
            ))
        })
    }

    /// Return the apparent partner if both zero pivots agree.
    ///
    /// The caller supplies the vertices in ascending order. On success the
    /// partner's vertices stay in `scratch.facet` or `scratch.cofacet`.
    pub(crate) fn zero_apparent(
        &self,
        vertices: &[usize],
        simplex: Simplex,
        dim: usize,
        pairing: Pairing,
        scratch: &mut PairScratch,
    ) -> Option<ApparentPair> {
        let PairScratch { facet, cofacet } = scratch;
        match pairing {
            Pairing::Facet => {
                let (f, k, _) = self.zero_pivot_facet_with(vertices, simplex, facet)?;
                let (back, _, _) = self.zero_pivot_cofacet_with(facet, f, dim - 1)?;
                (back.index == simplex.index).then_some(ApparentPair { other: f, k })
            }
            Pairing::Cofacet => {
                let (c, k, vertex) = self.zero_pivot_cofacet_with(vertices, simplex, dim)?;
                // At least one of the three highest vertices lies outside
                // any longest edge, so a lower omission cannot come first.
                if k + 2 < vertices.len() {
                    return None;
                }
                insert_vertex(cofacet, vertices, vertex, k);
                let first = k == vertices.len()
                    || self.equal_facet_position(cofacet, c.diameter) == Some(k);
                first.then_some(ApparentPair { other: c, k })
            }
        }
    }

    /// True when `simplex` is either half of a zero-apparent pair.
    pub(super) fn is_in_zero_apparent_pair(
        &self,
        vertices: &[usize],
        simplex: Simplex,
        dim: usize,
        scratch: &mut PairScratch,
    ) -> bool {
        self.zero_apparent(vertices, simplex, dim, Pairing::Cofacet, scratch)
            .is_some()
            || self
                .zero_apparent(vertices, simplex, dim, Pairing::Facet, scratch)
                .is_some()
    }
}

/// Write `vertices` with `added` inserted at position `at` into `out`. The
/// caller passes the enumerator's own position, so the insertion costs no
/// search.
#[inline]
pub(super) fn insert_vertex(out: &mut Vec<usize>, vertices: &[usize], added: usize, at: usize) {
    debug_assert_eq!(at, vertices.partition_point(|&v| v < added));
    out.clear();
    out.reserve(vertices.len() + 1);
    out.extend_from_slice(&vertices[..at]);
    out.push(added);
    out.extend_from_slice(&vertices[at..]);
}
