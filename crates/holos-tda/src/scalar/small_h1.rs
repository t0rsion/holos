//! H0 and H1 over F2 on graphs that fit one adjacency word per vertex.
use crate::reduce::EdgeKey;
use crate::union_find::UnionFind;
use crate::{Bar, Diagram, Engine, RipsParams};

const MAX_VERTICES: usize = u64::BITS as usize;

pub(crate) fn eligible(n: usize, params: &RipsParams) -> bool {
    (2..=MAX_VERTICES).contains(&n)
        && params.modulus == 2
        && params.engine == Engine::Auto
        && !params.collapse_edges
        && super::prefix::ordinary_h1(params)
}

struct Class {
    birth: f64,
    rows: Vec<u64>,
}

impl Class {
    fn add(&mut self, other: &Self) {
        for (a, b) in self.rows.iter_mut().zip(&other.rows) {
            *a ^= *b;
        }
    }

    fn close(self, death: f64, bars: &mut Vec<Bar>) {
        if self.birth < death {
            let bar = Bar {
                dim: 1,
                birth: self.birth,
                death,
            };
            // H0 births are zero. H1 deaths arrive in order, so a new
            // interval follows every interval with the same birth.
            let at = bars.partition_point(|b| b.canonical_cmp(&bar).is_le());
            bars.insert(at, bar);
        }
    }
}

fn low_bit(x: u64) -> u64 {
    x & x.wrapping_neg()
}

fn set(rows: &mut [u64], u: usize, v: usize) {
    rows[u] |= 1 << v;
    rows[v] |= 1 << u;
}

// Every common neighbor w requires x(uv) = x(uw) + x(vw).
fn extend(live: &mut Vec<Class>, u: usize, v: usize, common: u64, death: f64, bars: &mut Vec<Bar>) {
    for i in (0..live.len()).rev() {
        let rows = &mut live[i].rows;
        let ones = (rows[u] ^ rows[v]) & common;
        if ones == 0 {
            continue;
        }
        if ones == common {
            set(rows, u, v);
            continue;
        }
        // Two triangles force different values on uv. Younger survivors
        // agree on this pair. Adding the pivot to each older class that
        // disagrees preserves its birth and gives a basis of the kernel.
        let pair = low_bit(ones) | low_bit(common ^ ones);
        let pivot = live.remove(i);
        for other in &mut live[..i] {
            let values = (other.rows[u] ^ other.rows[v]) & pair;
            if values != 0 && values != pair {
                other.add(&pivot);
            }
        }
        pivot.close(death, bars);
    }
}

// The input contains precisely the admitted edges in EdgeKey order.
// Ranks let the caller recover endpoint edges before projecting ties.
pub(crate) fn solve(n: usize, edges: &[EdgeKey], ranked: bool) -> Option<Diagram> {
    debug_assert!((2..=MAX_VERTICES).contains(&n));
    let mut adjacency = [0_u64; MAX_VERTICES];
    let mut forest = UnionFind::new(n);
    let mut joins = 0usize;
    let mut live = Vec::new();
    let mut bars = vec![super::h0::bar(f64::INFINITY); n];
    for (i, key) in edges.iter().enumerate() {
        let [u, v] = key.vertices();
        let value = if ranked {
            (i + 1) as f64
        } else {
            key.diameter()
        };
        debug_assert_eq!(adjacency[u] & (1 << v), 0);
        let common = adjacency[u] & adjacency[v];
        set(&mut adjacency, u, v);
        if common != 0 {
            extend(&mut live, u, v, common, value, &mut bars);
            continue;
        }
        let (a, b) = (forest.find(u), forest.find(v));
        if a != b {
            forest.link(a, b);
            if value > 0.0 {
                bars[joins].death = value;
                joins += 1;
            } else {
                // Only H0 slots exist until the first positive death.
                bars.pop();
            }
        } else {
            // Cap live rows at n squared words before falling back.
            if live.len() == n {
                return None;
            }
            let mut rows = vec![0; n];
            set(&mut rows, u, v);
            live.push(Class { birth: value, rows });
        }
    }
    for class in live {
        class.close(f64::INFINITY, &mut bars);
    }
    Some(Diagram { bars })
}
