use std::collections::BTreeMap;

use crate::ProofError;
use crate::proof::Graph;

#[derive(Clone, Copy)]
pub(crate) struct FilteredEdge {
    pub(crate) vertices: [usize; 2],
    pub(crate) value: f64,
}

#[derive(Clone, Copy)]
pub(crate) struct FilteredTriangle {
    /// The edge rows for (u, v), (u, w), and (v, w), with u < v < w.
    pub(crate) rows: [usize; 3],
    pub(crate) value: f64,
}

impl FilteredTriangle {
    pub(super) fn vertices(self, edges: &[FilteredEdge]) -> [usize; 3] {
        let [uv, uw, vw] = self.rows;
        let [u, v] = edges[uv].vertices;
        let w = edges[uw].vertices[1];
        debug_assert_eq!(edges[uw].vertices[0], u);
        debug_assert_eq!(edges[vw].vertices, [v, w]);
        [u, v, w]
    }
}

/// Thresholded clique complex through dimension two in filtration order.
///
/// Edges and triangles are sorted by value, then by reverse combinatorial rank.
pub(crate) struct Complex {
    pub(crate) vertex_count: usize,
    pub(crate) edges: Vec<FilteredEdge>,
    pub(crate) triangles: Vec<FilteredTriangle>,
    edge_rows: BTreeMap<(usize, usize), usize>,
}

impl Complex {
    pub(crate) fn build(
        graph: &Graph,
        threshold: Option<f64>,
        max_edges: usize,
        max_triangles: usize,
    ) -> Result<Self, ProofError> {
        let threshold = threshold.unwrap_or(f64::INFINITY);
        if threshold.is_nan() || threshold < 0.0 {
            return Err(ProofError::new("threshold must be non-negative"));
        }
        let edges = build_edges(graph, threshold, max_edges)?;
        let edge_rows = edges
            .iter()
            .enumerate()
            .map(|(position, edge)| ((edge.vertices[0], edge.vertices[1]), position))
            .collect();
        let triangles = build_triangles(graph.vertex_count, &edges, max_triangles)?;
        Ok(Self {
            vertex_count: graph.vertex_count,
            edges,
            triangles,
            edge_rows,
        })
    }

    pub(crate) fn edge_position(&self, edge: (usize, usize)) -> Option<usize> {
        self.edge_rows.get(&edge).copied()
    }
}

fn build_edges(
    graph: &Graph,
    threshold: f64,
    max_edges: usize,
) -> Result<Vec<FilteredEdge>, ProofError> {
    let mut edges = Vec::new();
    for edge in graph.edges.iter().filter(|edge| edge.value <= threshold) {
        if edges.len() == max_edges {
            return Err(ProofError::new("filtered edge count exceeds the limit"));
        }
        edges.push(FilteredEdge {
            vertices: [edge.u, edge.v],
            value: edge.value,
        });
    }
    edges.sort_unstable_by(|left, right| {
        left.value
            .total_cmp(&right.value)
            .then_with(|| edge_rank(right.vertices).cmp(&edge_rank(left.vertices)))
    });
    Ok(edges)
}

fn build_triangles(
    vertex_count: usize,
    edges: &[FilteredEdge],
    max_triangles: usize,
) -> Result<Vec<FilteredTriangle>, ProofError> {
    let upper = upper_neighbors(vertex_count, edges);
    let mut triangles = Vec::new();
    for neighbors in &upper {
        for (position, &(v, uv)) in neighbors.iter().enumerate() {
            let mut left = position + 1;
            let mut right = 0;
            while left < neighbors.len() && right < upper[v].len() {
                let (w, uw) = neighbors[left];
                let (other, vw) = upper[v][right];
                match w.cmp(&other) {
                    std::cmp::Ordering::Less => left += 1,
                    std::cmp::Ordering::Greater => right += 1,
                    std::cmp::Ordering::Equal => {
                        if triangles.len() == max_triangles {
                            return Err(ProofError::new(
                                "filtered triangle count exceeds the limit",
                            ));
                        }
                        triangles.push(FilteredTriangle {
                            rows: [uv, uw, vw],
                            value: edges[uv].value.max(edges[uw].value).max(edges[vw].value),
                        });
                        left += 1;
                        right += 1;
                    }
                }
            }
        }
    }
    drop(upper);
    triangles.sort_unstable_by(|left, right| {
        left.value.total_cmp(&right.value).then_with(|| {
            triangle_rank(right.vertices(edges)).cmp(&triangle_rank(left.vertices(edges)))
        })
    });
    Ok(triangles)
}

fn upper_neighbors(vertex_count: usize, edges: &[FilteredEdge]) -> Vec<Vec<(usize, usize)>> {
    let mut upper = vec![Vec::new(); vertex_count];
    for (row, edge) in edges.iter().enumerate() {
        upper[edge.vertices[0]].push((edge.vertices[1], row));
    }
    for neighbors in &mut upper {
        neighbors.sort_unstable_by_key(|&(vertex, _)| vertex);
    }
    upper
}

fn edge_rank([u, v]: [usize; 2]) -> u128 {
    v as u128 * v.saturating_sub(1) as u128 / 2 + u as u128
}

fn triangle_rank([u, v, w]: [usize; 3]) -> u128 {
    let choose2 = v as u128 * v.saturating_sub(1) as u128 / 2;
    let choose3 = w as u128 * w.saturating_sub(1) as u128 * w.saturating_sub(2) as u128 / 6;
    u as u128 + choose2 + choose3
}

#[cfg(test)]
mod tests {
    use super::{Complex, Graph};

    fn complete_graph() -> Graph {
        let edges = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)].map(|(u, v)| (u, v, 1.0));
        Graph::from_triplets(4, &edges)
    }

    #[test]
    fn filtered_complex_rejects_edges_before_materializing_the_reduction() {
        let graph = complete_graph();
        let error = match Complex::build(&graph, None, 5, 4) {
            Ok(_) => panic!("edge limit was not enforced"),
            Err(error) => error,
        };
        assert_eq!(error.message(), "filtered edge count exceeds the limit");
    }

    #[test]
    fn filtered_complex_rejects_triangles_before_materializing_the_reduction() {
        let graph = complete_graph();
        let error = match Complex::build(&graph, None, 6, 3) {
            Ok(_) => panic!("triangle limit was not enforced"),
            Err(error) => error,
        };
        assert_eq!(error.message(), "filtered triangle count exceeds the limit");
    }
}
