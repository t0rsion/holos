use super::{KdNode, ThresholdRow, euclidean, kd_tree, point_slice, query_lower};
use crate::union_find::{UnionFind, kruskal};

/// Compute the enclosing radius for the CLI without storing the distance matrix.
#[cfg(feature = "cli")]
pub(crate) fn point_radius(points: &[f64], dimensions: usize) -> f64 {
    let n = points.len() / dimensions;
    let mut rows: Vec<_> = (0..n).map(|i| (i, 0.0f64)).collect();
    let mut radius = f64::INFINITY;
    while let Some((center, &(_, bound))) = rows
        .iter()
        .enumerate()
        .min_by(|(_, (_, a)), (_, (_, b))| a.total_cmp(b))
    {
        if bound >= radius {
            break;
        }
        let mut scan = |index| {
            // Removed rows have already contributed to every remaining maximum.
            let (i, mut maximum) = rows.swap_remove(index);
            let point = point_slice(points, dimensions, i);
            let mut farthest = None;
            for (position, (j, lower)) in rows.iter_mut().enumerate() {
                let distance = euclidean(point, point_slice(points, dimensions, *j));
                *lower = lower.max(distance);
                if distance > maximum {
                    maximum = distance;
                    farthest = Some(position);
                }
            }
            radius = radius.min(maximum);
            farthest
        };
        // The farthest point tightens bounds near the candidate center.
        let Some(farthest) = scan(center) else { break };
        scan(farthest);
    }
    if n == 0 { 0.0 } else { radius }
}

/// Return the unsorted H0 deaths of a validated point cloud.
pub(crate) fn forest_deaths(
    points: &[f64],
    n: usize,
    dimensions: usize,
    threshold: f64,
    edge_count: Option<&mut usize>,
) -> Vec<f64> {
    let nodes = kd_tree(points, n, dimensions);
    let mut deaths = Vec::with_capacity(n);
    let mut best = vec![Edge::NONE; n];
    let mut forest = UnionFind::new(n);
    let mut components = n;
    if let Some(count) = edge_count {
        if let Some(edges) = first_round(&nodes, points, dimensions, threshold, &mut best, count) {
            kruskal(n, edges, |weight| deaths.push(weight));
            return deaths;
        }
        components -= merge(&mut forest, &best, &mut deaths);
    }
    let mut labels = vec![Label::default(); n];
    while components > 1 {
        // All searches in a Borůvka round use the same component labels.
        mark_subtrees(&nodes, &mut forest, &mut labels);
        let search = Search {
            points,
            labels: &labels,
            threshold,
        };
        best.fill(Edge::NONE);
        for node in &nodes {
            let root = labels[node.point].root;
            if best[root].weight > 0.0 {
                let query = point_slice(points, dimensions, node.point);
                search.improve(&nodes, query, root, &mut best[root]);
            }
        }
        let joins = merge(&mut forest, &best, &mut deaths);
        if joins == 0 {
            break;
        }
        components -= joins;
    }
    deaths.extend(std::iter::repeat_n(f64::INFINITY, components));
    deaths
}

// Each pair occurs in one row and can improve either endpoint's minimum.
fn first_round(
    nodes: &[KdNode],
    points: &[f64],
    dimensions: usize,
    threshold: f64,
    best: &mut [Edge],
    count: &mut usize,
) -> Option<Vec<(f64, u32, u32)>> {
    let mut row = ThresholdRow::default();
    // A sparse edge list can finish the forest without more tree searches.
    let limit = nodes.len().saturating_mul(16);
    let mut sparse = Some(Vec::new());
    let mut edges = 0;
    for (i, query) in points.chunks_exact(dimensions).enumerate().skip(1) {
        query_lower(nodes, points, i, query, threshold, &mut row);
        edges += row.edges.len();
        if edges > limit {
            sparse = None;
        } else if let Some(list) = &mut sparse {
            list.extend(
                row.edges
                    .iter()
                    .map(|&(j, weight)| (weight, i as u32, j as u32)),
            );
        }
        for (j, weight) in row.edges.drain(..) {
            for (source, target) in [(i, j), (j, i)] {
                if weight < best[source].weight {
                    best[source] = Edge { weight, target };
                }
            }
        }
    }
    *count = edges;
    sparse
}

#[derive(Clone, Copy, Default)]
struct Label {
    root: usize,
    uniform: bool,
}

impl Label {
    fn contains_only(self, root: usize) -> bool {
        self.uniform && self.root == root
    }
}

fn mark_subtrees(nodes: &[KdNode], forest: &mut UnionFind, labels: &mut [Label]) -> Option<Label> {
    let (lower, rest) = nodes.split_at(nodes.len() / 2);
    let (node, upper) = rest.split_first()?;
    let root = forest.find(node.point);
    let left = mark_subtrees(lower, forest, labels).is_none_or(|child| child.contains_only(root));
    let right = mark_subtrees(upper, forest, labels).is_none_or(|child| child.contains_only(root));
    let label = Label {
        root,
        uniform: left && right,
    };
    labels[node.point] = label;
    Some(label)
}

#[derive(Clone, Copy)]
struct Edge {
    weight: f64,
    target: usize,
}

impl Edge {
    const NONE: Self = Self {
        weight: f64::INFINITY,
        target: 0,
    };
}

struct Search<'a> {
    points: &'a [f64],
    labels: &'a [Label],
    threshold: f64,
}

impl Search<'_> {
    fn improve(&self, nodes: &[KdNode], query: &[f64], root: usize, best: &mut Edge) {
        let (lower, rest) = nodes.split_at(nodes.len() / 2);
        let Some((node, upper)) = rest.split_first() else {
            return;
        };
        let label = self.labels[node.point];
        if label.contains_only(root) {
            return;
        }
        let pivot = point_slice(self.points, query.len(), node.point);
        let delta = query[node.axis] - pivot[node.axis];
        let (near, far) = if delta < 0.0 {
            (lower, upper)
        } else {
            (upper, lower)
        };
        self.improve(near, query, root, best);
        // The split gap bounds the distances to the pivot and the far side from below.
        let gap = delta.abs();
        if gap > self.threshold || gap >= best.weight {
            return;
        }
        if label.root != root {
            let weight = euclidean(query, pivot);
            if weight <= self.threshold && weight < best.weight {
                best.weight = weight;
                best.target = label.root;
            }
        }
        if gap < best.weight {
            self.improve(far, query, root, best);
        }
    }
}

fn merge(forest: &mut UnionFind, best: &[Edge], deaths: &mut Vec<f64>) -> usize {
    let mut joins = 0;
    for (source, edge) in best.iter().enumerate() {
        if !edge.weight.is_finite() {
            continue;
        }
        let a = forest.find(source);
        let b = forest.find(edge.target);
        // Tied choices can form a cycle. Only successful joins change H0.
        if a != b {
            forest.link(a, b);
            joins += 1;
            if edge.weight > 0.0 {
                deaths.push(edge.weight);
            }
        }
    }
    joins
}

#[cfg(test)]
mod tests;
