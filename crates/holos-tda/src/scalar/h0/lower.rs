//! H0 from consecutive rows of a lower distance matrix.

use crate::Diagram;

#[cfg(test)]
mod tests;

/// Every finite link points to a later vertex. Links preserve components
/// through the cutoff, but need not be input edges.
pub(crate) struct Forest {
    links: Vec<(usize, f64)>,
    maxima: Vec<f64>,
    cutoff: Option<f64>,
}

impl Forest {
    pub(crate) fn new(cutoff: Option<f64>) -> Self {
        Self {
            cutoff,
            links: vec![(0, f64::INFINITY)],
            maxima: vec![0.0],
        }
    }

    pub(crate) fn add(&mut self, row: &mut [f64]) {
        let k = self.links.len();
        debug_assert_eq!(row.len(), k);
        if self.cutoff.is_none() {
            let mut maximum = 0.0f64;
            for (m, &d) in self.maxima.iter_mut().zip(row.iter()) {
                *m = m.max(d);
                maximum = maximum.max(d);
            }
            self.maxima.push(maximum);
        }
        let cutoff = self.cutoff.unwrap_or(f64::INFINITY);

        // Of the links i-p and i-k, keep the cheaper one and move the
        // other to p-k. Below the larger weight the same link is active.
        // At or above it both choices connect all three vertices.
        for (i, link) in self.links.iter_mut().enumerate() {
            let (p, w) = *link;
            let d = row[i];
            if d > cutoff {
                continue;
            }
            let heavy = if d <= w {
                *link = (k, d);
                w
            } else {
                d
            };
            if heavy < row[p] {
                row[p] = heavy;
            }
        }
        self.links.push((k, f64::INFINITY));
    }

    pub(crate) fn threshold(&self) -> f64 {
        self.cutoff
            .unwrap_or_else(|| self.maxima.iter().copied().fold(f64::INFINITY, f64::min))
    }

    pub(crate) fn diagram(self, threshold: f64) -> Diagram {
        let bars = self
            .links
            .into_iter()
            .filter_map(|(_, weight)| super::forest_bar(weight, threshold))
            .collect();
        let mut diagram = Diagram { bars };
        diagram.canonicalize();
        diagram
    }
}
