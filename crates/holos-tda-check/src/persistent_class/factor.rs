//! Compare an oriented edge cochain with one checked class.

use std::collections::BTreeMap;

use crate::ProofError;
use crate::replay::is_coboundary;

use super::VerifiedPersistentClass;
use super::verify::{add_edge_coefficient, evaluate_cycle};

impl VerifiedPersistentClass {
    /// Return the factor of the checked class after restriction to `scale`.
    ///
    /// The result is `Some(a)` if the input minus `a` times the checked
    /// cocycle is a coboundary in the checked field. Zero denotes a
    /// coboundary and one denotes the same class. A nonclosed cochain or
    /// a class outside this span gives `None`.
    ///
    /// Each row gives `(u, v, coefficient)`. Reversing an edge negates its
    /// coefficient. Repeated rows add modulo [`Self::modulus`]. Only source
    /// edges of weight at most `scale` contribute. Omitted coefficients are
    /// zero. The comparison gives no information about discarded terms.
    ///
    /// # Errors
    ///
    /// The scale must be finite and lie between birth and [`Self::scale`],
    /// inclusive. Every row must use two distinct source vertices.
    pub fn restricted_cochain_factor(
        &self,
        scale: f64,
        terms: &[(usize, usize, i64)],
    ) -> Result<Option<u32>, ProofError> {
        if !scale.is_finite() || scale < self.interval().birth || scale > self.scale() {
            return Err(ProofError::new(
                "cochain scale must lie between birth and the checked scale",
            ));
        }
        // The decoder checks strict endpoint order before replay.
        let edges: Vec<_> = self
            .source()
            .iter()
            .filter(|edge| edge.value() <= scale)
            .map(|edge| (edge.u(), edge.v()))
            .collect();
        let p = u64::from(self.modulus());
        let mut residual = self.restrict_terms(&edges, terms)?;
        // The checked birth cycle pairs to one with every allowed restriction.
        let factor = evaluate_cycle(self.cycle(), p, |edge| {
            residual.get(&edge).copied().unwrap_or(0)
        });
        if factor != 0 {
            for term in self.cocycle() {
                let edge = (term.u(), term.v());
                if edges.binary_search(&edge).is_ok() {
                    let value = factor * u64::from(term.coefficient()) % p;
                    add_edge_coefficient(&mut residual, edge, p - value, p);
                }
            }
        }
        Ok(is_coboundary(self.vertex_count(), &edges, &residual, p).then_some(factor as u32))
    }

    fn restrict_terms(
        &self,
        edges: &[(usize, usize)],
        terms: &[(usize, usize, i64)],
    ) -> Result<BTreeMap<(usize, usize), u64>, ProofError> {
        let p = u64::from(self.modulus());
        let mut values = BTreeMap::new();
        for &(u, v, k) in terms {
            if u == v || u.max(v) >= self.vertex_count() {
                return Err(ProofError::new("invalid cochain edge"));
            }
            let edge = (u.min(v), u.max(v));
            if edges.binary_search(&edge).is_ok() {
                let value = k.rem_euclid(i64::from(self.modulus())) as u64;
                let oriented = if u < v { value } else { p - value };
                add_edge_coefficient(&mut values, edge, oriented, p);
            }
        }
        Ok(values)
    }
}
