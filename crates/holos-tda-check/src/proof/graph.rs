/// One weighted edge in a checked source graph.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PersistentSourceEdge {
    pub(crate) u: usize,
    pub(crate) v: usize,
    pub(crate) value: f64,
}

impl PersistentSourceEdge {
    /// Return the lower endpoint.
    pub fn u(&self) -> usize {
        self.u
    }

    /// Return the higher endpoint.
    pub fn v(&self) -> usize {
        self.v
    }

    /// Return the source edge weight.
    pub fn value(&self) -> f64 {
        self.value
    }
}

pub(crate) struct Graph {
    pub(crate) vertex_count: usize,
    pub(crate) edges: Vec<PersistentSourceEdge>,
}

impl Graph {
    pub(crate) fn get(&self, u: usize, v: usize) -> f64 {
        // The wire decoder requires strict endpoint order.
        self.edges
            .binary_search_by_key(&(u.min(v), u.max(v)), |edge| (edge.u, edge.v))
            .map_or(f64::INFINITY, |i| self.edges[i].value)
    }

    #[cfg(test)]
    pub(crate) fn from_triplets(vertex_count: usize, data: &[(usize, usize, f64)]) -> Self {
        let mut edges = data
            .iter()
            .map(|&(u, v, value)| PersistentSourceEdge { u, v, value })
            .collect::<Vec<_>>();
        edges.sort_unstable_by_key(|edge| (edge.u, edge.v));
        assert!(edges.iter().all(|e| e.u < e.v && e.v < vertex_count));
        assert!(edges.is_sorted_by(|a, b| (a.u, a.v) < (b.u, b.v)));
        Self {
            vertex_count,
            edges,
        }
    }
}
