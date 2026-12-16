use super::domination::always_retest;
use super::preparation::{EdgeRec, Prepared};

/// Closed neighborhoods of live edges and of live edges at the current level.
pub(super) struct Bitmap {
    live: Vec<u64>,
    active: Vec<u64>,
    members: Vec<u64>,
    cursor: usize,
}

/// A conclusive test at the edge's birth, with the full neighborhood count.
#[derive(Debug, PartialEq, Eq)]
pub(super) struct Probe {
    pub(super) common: usize,
    pub(super) apex: Option<usize>,
}

fn zeros(len: usize) -> Option<Vec<u64>> {
    let mut words = Vec::new();
    words.try_reserve_exact(len).ok()?;
    words.resize(len, 0);
    Some(words)
}

fn bit(x: usize) -> u64 {
    1 << (x % 64)
}

fn clear(rows: &mut [u64], stride: usize, u: usize, v: usize) {
    rows[u * stride + v / 64] &= !bit(v);
    rows[v * stride + u / 64] &= !bit(u);
}

impl Bitmap {
    /// Budget at most one word per edge, including the member buffer.
    pub(super) fn new(graph: &Prepared) -> Option<Self> {
        let n = graph.run.n;
        let stride = n.div_ceil(64);
        let len = n.checked_mul(stride)?;
        if len > graph.edges.len().saturating_sub(stride) / 2
            || !graph
                .edges
                .iter()
                .any(|e| always_retest(&graph.adj, e.u, e.v))
        {
            return None;
        }
        let mut live = zeros(len)?;
        for (x, neighbors) in graph.adj.iter().enumerate() {
            let row = &mut live[x * stride..][..stride];
            row[x / 64] |= bit(x);
            for &(y, _, _) in neighbors {
                row[y / 64] |= bit(y);
            }
        }
        Some(Self {
            live,
            active: zeros(len)?,
            members: zeros(stride)?,
            cursor: 0,
        })
    }

    pub(super) fn start_pass(&mut self) {
        self.active.copy_from_slice(&self.live);
        self.cursor = 0;
    }

    pub(super) fn remove(&mut self, u: usize, v: usize) {
        let stride = self.members.len();
        clear(&mut self.live, stride, u, v);
        clear(&mut self.active, stride, u, v);
    }

    /// The schedule descends by value. Keep the whole tie until the next
    /// lower value, including live edges that this pass skipped.
    fn advance(&mut self, edges: &[EdgeRec], value: f64) {
        while edges[self.cursor].value > value {
            let edge = &edges[self.cursor];
            if edge.alive {
                clear(&mut self.active, self.members.len(), edge.u, edge.v);
            }
            self.cursor += 1;
        }
    }

    /// Return the full common-neighborhood size and the first apex.
    /// Defer to the weighted test if a later entrant might break the apex.
    pub(super) fn probe(&mut self, graph: &Prepared, index: usize) -> Option<Probe> {
        let edge = &graph.edges[index];
        let (u, v) = (edge.u, edge.v);
        let stride = self.members.len();
        if !always_retest(&graph.adj, u, v) {
            return None;
        }
        self.advance(&graph.edges, edge.value);
        for (i, word) in self.members.iter_mut().enumerate() {
            *word = self.active[u * stride + i] & self.active[v * stride + i];
        }
        self.members[u / 64] &= !bit(u);
        self.members[v / 64] &= !bit(v);
        let apex = self.first_apex();
        let mut count = 0;
        for i in 0..stride {
            let common = self.live[u * stride + i] & self.live[v * stride + i];
            if apex.is_some_and(|w| common & !self.active[w * stride + i] != 0) {
                return None;
            }
            count += common.count_ones() as usize;
        }
        // Both endpoints belong to the intersection of their closed neighborhoods.
        Some(Probe {
            common: count - 2,
            apex,
        })
    }

    fn first_apex(&self) -> Option<usize> {
        let stride = self.members.len();
        for (i, &members) in self.members.iter().enumerate() {
            let mut possible = members;
            while possible != 0 {
                let w = i * 64 + possible.trailing_zeros() as usize;
                let row = &self.active[w * stride..][..stride];
                let Some(x) = self.missing(row) else {
                    return Some(w);
                };
                // The nonedge (w, x) rules out both vertices. Every apex
                // must belong to both closed neighborhoods.
                possible &= row[i] & self.active[x * stride + i];
            }
        }
        None
    }

    fn missing(&self, row: &[u64]) -> Option<usize> {
        self.members
            .iter()
            .zip(row)
            .enumerate()
            .find_map(|(i, (&m, &r))| {
                let gap = m & !r;
                (gap != 0).then(|| i * 64 + gap.trailing_zeros() as usize)
            })
    }
}
