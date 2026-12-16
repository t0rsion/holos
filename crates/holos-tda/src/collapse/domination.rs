use super::preparation::AdjEntry;

/// Common neighbors and the vertices active at the current level, both in vertex order.
#[derive(Default)]
pub(super) struct Scratch {
    pub(super) cands: Vec<(usize, f64)>,
    members: Vec<usize>,
}

const MARK_LIMIT: usize = 64;

/// The original degrees alone can force a full retest after a removal.
pub(super) fn always_retest(adj: &[Vec<AdjEntry>], u: usize, v: usize) -> bool {
    adj[u].len().min(adj[v].len()) > 2 * MARK_LIMIT
}

/// Look up neighbors in increasing vertex order. A short query list probes
/// the row by binary search. A longer list shares one forward cursor.
fn neighbor_lookup(row: &[AdjEntry], queries: usize) -> impl FnMut(usize) -> Option<AdjEntry> + '_ {
    let mut i = 0;
    move |vertex| {
        if queries * 16 < row.len() {
            let index = row.binary_search_by_key(&vertex, |entry| entry.0).ok()?;
            return Some(row[index]);
        }
        while i < row.len() && row[i].0 < vertex {
            i += 1;
        }
        row.get(i).copied().filter(|entry| entry.0 == vertex)
    }
}

fn collect_candidates(
    left: &[AdjEntry],
    right: &[AdjEntry],
    value: f64,
    terminal: f64,
    s: &mut Scratch,
) {
    s.cands.clear();
    s.members.clear();
    let (short, long) = if left.len() <= right.len() {
        (left, right)
    } else {
        (right, left)
    };
    if short.len() <= 1 {
        return;
    }
    let mut lookup = neighbor_lookup(long, short.len());
    for &(x, d, _) in short {
        let Some((_, other, _)) = lookup(x) else {
            continue;
        };
        let birth = value.max(d).max(other);
        if birth.is_finite() && birth <= terminal {
            s.cands.push((x, birth));
            if birth == value {
                s.members.push(x);
            }
        }
    }
}

fn first_apex(adj: &[Vec<AdjEntry>], members: &[usize], level: f64) -> Option<usize> {
    members.iter().copied().find(|&w| {
        let mut lookup = neighbor_lookup(&adj[w], members.len());
        members
            .iter()
            .all(|&x| x == w || lookup(x).is_some_and(|(_, distance, _)| distance <= level))
    })
}

/// The apex still covers all current members at every later level.
/// It first fails when a vertex enters before its edge to the apex.
fn next_failure(row: &[AdjEntry], s: &Scratch, level: f64) -> Option<f64> {
    let future = s.cands.len() - s.members.len();
    if future == 0 {
        return None;
    }
    let mut lookup = neighbor_lookup(row, future);
    let mut first = f64::INFINITY;
    for &(x, birth) in &s.cands {
        if birth > level && birth < first && lookup(x).is_none_or(|(_, d, _)| d > birth) {
            first = birth;
        }
    }
    first.is_finite().then_some(first)
}

/// Return the witness segments of a removable edge. Keep all common
/// neighbors in `s.cands` for the neighborhood counter and dirty marking.
pub(super) fn test_edge(
    adj: &[Vec<AdjEntry>],
    u: usize,
    v: usize,
    a: f64,
    terminal: f64,
    s: &mut Scratch,
) -> Option<Vec<(f64, usize)>> {
    collect_candidates(&adj[u], &adj[v], a, terminal, s);
    let mut level = a;
    let mut apex = first_apex(adj, &s.members, level)?;
    let mut segments = vec![(level, apex)];
    while let Some(next) = next_failure(&adj[apex], s, level) {
        level = next;
        s.members.clear();
        s.members.extend(
            s.cands
                .iter()
                .filter_map(|&(x, birth)| (birth <= level).then_some(x)),
        );
        apex = first_apex(adj, &s.members, level)?;
        segments.push((level, apex));
    }
    Some(segments)
}

/// Mark the live edges among the endpoints and their common neighbors.
/// Only the weighted test populates `s.cands`. The bitmap can decide an
/// edge only when the degree check skips marking.
pub(super) fn mark_dirty(
    adj: &[Vec<AdjEntry>],
    dirty: &mut [bool],
    u: usize,
    v: usize,
    s: &mut Scratch,
) -> bool {
    if always_retest(adj, u, v) || s.cands.len() + 2 > MARK_LIMIT {
        return false;
    }
    let vertices = &mut s.members;
    vertices.clear();
    vertices.extend(s.cands.iter().map(|&(x, _)| x));
    vertices.extend([u, v]);
    vertices.sort_unstable();
    for (i, &x) in vertices.iter().enumerate() {
        let tail = &vertices[i + 1..];
        let mut lookup = neighbor_lookup(&adj[x], tail.len());
        for &y in tail {
            if let Some((_, _, index)) = lookup(y).filter(|entry| entry.1.is_finite()) {
                dirty[index] = true;
            }
        }
    }
    true
}
