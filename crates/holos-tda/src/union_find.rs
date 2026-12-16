//! Union-find with path compression and union by rank.

pub struct UnionFind {
    parent: Vec<usize>,
    rank: Vec<u8>,
}

impl UnionFind {
    pub fn new(n: usize) -> Self {
        Self {
            parent: (0..n).collect(),
            rank: vec![0; n],
        }
    }

    pub fn find(&mut self, mut x: usize) -> usize {
        let mut root = x;
        while self.parent[root] != root {
            root = self.parent[root];
        }
        while self.parent[x] != root {
            let next = self.parent[x];
            self.parent[x] = root;
            x = next;
        }
        root
    }

    /// Merge two trees by rank. `x` and `y` must both be roots.
    pub fn link(&mut self, x: usize, y: usize) {
        debug_assert!(self.parent[x] == x && self.parent[y] == y);
        if self.rank[x] < self.rank[y] {
            self.parent[x] = y;
        } else {
            self.parent[y] = x;
            if self.rank[x] == self.rank[y] {
                self.rank[x] += 1;
            }
        }
    }
}

/// Emit positive join weights in order and one infinite death per remaining component.
pub(crate) fn kruskal(
    mut components: usize,
    mut edges: Vec<(f64, u32, u32)>,
    mut emit: impl FnMut(f64),
) {
    edges.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
    let mut forest = UnionFind::new(components);
    for (weight, u, v) in edges {
        let u = forest.find(u as usize);
        let v = forest.find(v as usize);
        if u == v {
            continue;
        }
        forest.link(u, v);
        components -= 1;
        if weight > 0.0 {
            emit(weight);
        }
        if components == 1 {
            break;
        }
    }
    for _ in 0..components {
        emit(f64::INFINITY);
    }
}
