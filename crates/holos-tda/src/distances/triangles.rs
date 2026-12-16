//! Triangle traversal for graphs with sorted, distinct neighbors.

pub(crate) fn upper_neighbors(
    vertex_count: usize,
    ordered_edges: impl IntoIterator<Item = (usize, usize)>,
) -> Vec<Vec<usize>> {
    let mut upper = vec![Vec::new(); vertex_count];
    for (u, v) in ordered_edges {
        upper[u].push(v);
    }
    upper
}

/// Visit each triangle once in lexicographic order. Reverse edges are optional.
pub(crate) fn triangles(rows: &[Vec<usize>]) -> impl Iterator<Item = [usize; 3]> + '_ {
    rows.iter().enumerate().flat_map(move |(u, row)| {
        let upper = &row[row.partition_point(|&v| v <= u)..];
        upper.iter().enumerate().flat_map(move |(i, &v)| {
            let other = &rows[v];
            let right = &other[other.partition_point(|&w| w <= v)..];
            intersect_by_key(&upper[i + 1..], right, |&vertex| vertex).map(move |(&w, _)| [u, v, w])
        })
    })
}

pub(crate) fn intersect_by_key<'a, T>(
    mut left: &'a [T],
    mut right: &'a [T],
    key: impl Fn(&T) -> usize + 'a,
) -> impl Iterator<Item = (&'a T, &'a T)> {
    std::iter::from_fn(move || {
        while let (Some((a, rest_a)), Some((b, rest_b))) = (left.split_first(), right.split_first())
        {
            match key(a).cmp(&key(b)) {
                std::cmp::Ordering::Less => left = rest_a,
                std::cmp::Ordering::Greater => right = rest_b,
                std::cmp::Ordering::Equal => {
                    left = rest_a;
                    right = rest_b;
                    return Some((a, b));
                }
            }
        }
        None
    })
}
