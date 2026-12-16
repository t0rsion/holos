//! Filtered edge and triangle complexes for certificate reduction.

use std::cmp::Ordering;

use rustc_hash::FxHashMap;

use crate::SparseDistanceMatrix;

use super::super::model::{CertificateError, CertificateLimits, CertificateResult};
use super::columns::SparseColumn;

#[derive(Debug, Clone, Copy)]
pub(crate) struct FilteredEdge {
    pub(crate) vertices: [usize; 2],
    pub(crate) value: f64,
}

#[derive(Debug, Clone, Copy)]
pub(crate) struct FilteredTriangle {
    // Faces opposite u, v, and w in that order, with u < v < w.
    rows: [usize; 3],
    pub(crate) value: f64,
}

impl FilteredTriangle {
    pub(in crate::certificate) fn vertices(self, edges: &[FilteredEdge]) -> [usize; 3] {
        let [vw, uw, uv] = self.rows;
        let [u, v] = edges[uv].vertices;
        let w = edges[vw].vertices[1];
        debug_assert_eq!(edges[uw].vertices, [u, w]);
        [u, v, w]
    }

    fn compare(self, other: Self, edges: &[FilteredEdge]) -> Ordering {
        self.value
            .total_cmp(&other.value)
            .then_with(|| reverse_colex(self.vertices(edges), other.vertices(edges)))
    }
}

// At equal weights, larger combinatorial ranks enter first.
fn reverse_colex<const N: usize>(a: [usize; N], b: [usize; N]) -> Ordering {
    b.iter().rev().cmp(a.iter().rev())
}

pub(crate) struct FilteredComplex {
    pub(crate) vertex_count: usize,
    pub(crate) edges: Vec<FilteredEdge>,
    pub(crate) triangles: Vec<FilteredTriangle>,
    pub(crate) edge_rows: FxHashMap<(usize, usize), usize>,
}

pub(in crate::certificate) struct BoundaryMatrix<'a, const N: usize> {
    pub(in crate::certificate) label: &'static str,
    pub(in crate::certificate) count: usize,
    pub(in crate::certificate) row_count: usize,
    pub(in crate::certificate) modulus: u32,
    complex: &'a FilteredComplex,
    rows: fn(&FilteredComplex, usize, u64) -> [(usize, u64); N],
}

impl<const N: usize> BoundaryMatrix<'_, N> {
    pub(in crate::certificate) fn boundary(&self, index: usize) -> [(usize, u64); N] {
        (self.rows)(self.complex, index, u64::from(self.modulus))
    }

    pub(in crate::certificate) fn columns(&self) -> impl ExactSizeIterator<Item = SparseColumn> {
        (0..self.count).map(move |index| {
            let mut column = SparseColumn::with_capacity(N);
            for (row, coefficient) in self.boundary(index) {
                column.insert(row, coefficient);
            }
            column
        })
    }
}

impl FilteredComplex {
    fn triangle(&self, [u, v, w]: [usize; 3]) -> Option<FilteredTriangle> {
        let rows = [
            *self.edge_rows.get(&(v, w))?,
            *self.edge_rows.get(&(u, w))?,
            *self.edge_rows.get(&(u, v))?,
        ];
        let [a, b, c] = rows.map(|i| self.edges[i].value);
        Some(FilteredTriangle {
            rows,
            value: a.max(b).max(c),
        })
    }

    pub(crate) fn triangle_position(&self, vertices: [usize; 3]) -> Option<usize> {
        // Search by the actual filtration value before checking the claimed death.
        let target = self.triangle(vertices)?;
        self.triangles
            .binary_search_by(|triangle| triangle.compare(target, &self.edges))
            .ok()
    }

    pub(crate) fn build(
        input: &SparseDistanceMatrix,
        threshold: f64,
        limits: CertificateLimits,
    ) -> std::result::Result<Self, CertificateError> {
        let edges = filtered_edges(input, threshold, limits.max_edges)?;
        let edge_rows: FxHashMap<_, _> = edges
            .iter()
            .enumerate()
            .map(|(index, edge)| ((edge.vertices[0], edge.vertices[1]), index))
            .collect();
        let mut complex = Self {
            vertex_count: input.len(),
            edges,
            triangles: Vec::new(),
            edge_rows,
        };
        complex.build_triangles(limits.max_triangles)?;
        Ok(complex)
    }

    fn build_triangles(&mut self, maximum: usize) -> CertificateResult<()> {
        let upper = upper_adjacency(self.vertex_count, &self.edges);
        for vertices in crate::distances::triangles(&upper) {
            if self.triangles.len() == maximum {
                return Err(CertificateError::new(format!(
                    "triangle count exceeds the limit {maximum}"
                )));
            }
            let triangle = self
                .triangle(vertices)
                .expect("all three edges are in the adjacency");
            self.triangles.push(triangle);
        }
        drop(upper);
        self.triangles
            .sort_unstable_by(|a, b| a.compare(*b, &self.edges));
        Ok(())
    }

    pub(in crate::certificate) fn edge_boundaries(&self, modulus: u32) -> BoundaryMatrix<'_, 2> {
        BoundaryMatrix {
            label: "edge",
            count: self.edges.len(),
            row_count: self.vertex_count,
            modulus,
            complex: self,
            rows: |complex, index, p| {
                let [u, v] = complex.edges[index].vertices;
                [(u, p - 1), (v, 1)]
            },
        }
    }

    pub(in crate::certificate) fn triangle_boundaries(
        &self,
        modulus: u32,
    ) -> BoundaryMatrix<'_, 3> {
        BoundaryMatrix {
            label: "triangle",
            count: self.triangles.len(),
            row_count: self.edges.len(),
            modulus,
            complex: self,
            rows: |complex, index, p| {
                let [vw, uw, uv] = complex.triangles[index].rows;
                [(vw, 1), (uw, p - 1), (uv, 1)]
            },
        }
    }
}

fn filtered_edges(
    input: &SparseDistanceMatrix,
    threshold: f64,
    maximum: usize,
) -> CertificateResult<Vec<FilteredEdge>> {
    let mut edges: Vec<_> = input
        .edges()
        .filter(|&(_, _, value)| value <= threshold)
        .map(|(u, v, value)| FilteredEdge {
            vertices: [u, v],
            value,
        })
        .collect();
    if edges.len() > maximum {
        return Err(CertificateError::new(format!(
            "{} filtered edges exceed the limit {maximum}",
            edges.len()
        )));
    }
    edges.sort_unstable_by(|a, b| {
        a.value
            .total_cmp(&b.value)
            .then_with(|| reverse_colex(a.vertices, b.vertices))
    });
    Ok(edges)
}

fn upper_adjacency(vertex_count: usize, edges: &[FilteredEdge]) -> Vec<Vec<usize>> {
    let mut upper = vec![Vec::new(); vertex_count];
    for edge in edges {
        upper[edge.vertices[0]].push(edge.vertices[1]);
    }
    for neighbors in &mut upper {
        neighbors.sort_unstable();
    }
    upper
}
