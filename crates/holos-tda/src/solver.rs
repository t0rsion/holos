//! Entry point for a persistence computation: validate parameters, choose the
//! coefficient field, and run the reduction engine. The algorithm lives in
//! [`crate::reduce`], and the field arithmetic lives in [`crate::field`].

use crate::combinadic::BinomialTable;
use crate::distances::Distances;
use crate::field::{Fp, MODULUS_LIMIT, Z2, is_prime};
use crate::reduce::{Engine, H1Capture, H1Pairs};
use crate::{Diagram, Error, Result, RipsParams};

pub(crate) fn compute<D: Distances + Sync>(dist: &D, params: &RipsParams) -> Result<Diagram> {
    use crate::scalar::small_h1;

    if small_h1::eligible(dist.len(), params) {
        validate_params(params)?;
        check_indices(dist.len(), params)?;
        let cutoff = params.threshold.unwrap_or_else(|| dist.default_threshold());
        let (edges, _) = crate::reduce::EdgeKey::through(dist, cutoff);
        if let Some(diagram) = small_h1::solve(dist.len(), &edges, false) {
            return Ok(diagram);
        }
    }
    let (diagram, _) = solve(dist, params, H1Capture::default())?;
    Ok(diagram)
}

pub(crate) fn capture_h1(
    dist: &crate::SparseDistanceMatrix,
    params: &RipsParams,
    capture: H1Capture<'_>,
) -> Result<(Diagram, H1Pairs)> {
    // An apparent pair has a signed leading edge and no tail. Class
    // reduction can recover it on demand. Cycle reconstruction needs
    // every paired triangle in the registry.
    let fixed = RipsParams {
        max_dim: params.max_dim,
        threshold: params.threshold,
        modulus: params.modulus,
        threads: params.threads,
        use_apparent_pairs: !capture.keep_pairs,
        use_adjacency_rows: !capture.keep_pairs,
        ..RipsParams::default()
    };
    solve(dist, &fixed, capture)
}

pub(crate) fn solve<D: Distances + Sync>(
    dist: &D,
    params: &RipsParams,
    capture: H1Capture<'_>,
) -> Result<(Diagram, H1Pairs)> {
    let p = validate_params(params)?;
    if p == 2 {
        compute_impl(dist, Z2, params, capture)
    } else {
        compute_impl(dist, Fp::new(p), params, capture)
    }
}

fn compute_impl<C, D>(
    dist: &D,
    ops: C,
    params: &RipsParams,
    capture: H1Capture<'_>,
) -> Result<(Diagram, H1Pairs)>
where
    C: crate::field::Coeffs + Sync,
    D: Distances + Sync,
{
    let mut diagram = Diagram::default();
    if dist.len() == 0 {
        return Ok((diagram, H1Pairs::default()));
    }
    let engine = Engine::new(dist, params, ops)?;
    let pairs = engine.run(&mut diagram, capture);
    diagram.canonicalize();
    Ok((diagram, pairs))
}

pub(crate) fn check_indices(n: usize, params: &RipsParams) -> Result<()> {
    let dim = params.max_dim.min(n.saturating_sub(1));
    BinomialTable::checked_len(n, dim + 2, params.modulus)?;
    Ok(())
}

pub(crate) fn validate_params(params: &RipsParams) -> Result<u64> {
    if let Some(t) = params.threshold {
        if t.is_nan() || t < 0.0 {
            return Err(Error::InvalidInput(format!(
                "threshold must be non-negative, got {t}"
            )));
        }
    }
    validate_modulus(params.modulus)
}

pub(crate) fn validate_modulus(modulus: u32) -> Result<u64> {
    let p = u64::from(modulus);
    if !is_prime(p) || p >= MODULUS_LIMIT {
        return Err(Error::InvalidInput(format!(
            "modulus must be a prime below {MODULUS_LIMIT}, got {p}"
        )));
    }
    Ok(p)
}

#[cfg(test)]
mod tests {
    use crate::{DistanceMatrix, RipsParams, rips_persistence};

    #[test]
    fn triangle_unit_distances() {
        let dist = DistanceMatrix::from_condensed(vec![1.0, 1.0, 1.0]).unwrap();
        let d = rips_persistence(&dist, &RipsParams::new(1)).unwrap();
        let h0: Vec<_> = d.in_dim(0).collect();
        assert_eq!(h0.len(), 3);
        assert_eq!(h0.iter().filter(|b| b.is_essential()).count(), 1);
        assert_eq!(h0.iter().filter(|b| b.death == 1.0).count(), 2);
        // The loop forms and fills at the same scale: zero persistence.
        assert_eq!(d.in_dim(1).count(), 0);
    }

    #[test]
    fn square_has_one_h1_bar() {
        let s = 2.0f64.sqrt();
        // Vertices of a unit square: sides 1, diagonals sqrt(2).
        let dist = DistanceMatrix::from_condensed(vec![1.0, s, 1.0, 1.0, s, 1.0]).unwrap();
        let d = rips_persistence(&dist, &RipsParams::new(1).with_threshold(2.0)).unwrap();
        assert_eq!(d.in_dim(0).filter(|b| b.is_essential()).count(), 1);
        assert_eq!(d.in_dim(0).count(), 4);
        let h1: Vec<_> = d.in_dim(1).collect();
        assert_eq!(h1.len(), 1);
        assert_eq!(h1[0].birth, 1.0);
        assert_eq!(h1[0].death, s);
    }

    #[test]
    fn two_components() {
        let inf = f64::INFINITY;
        let dist = DistanceMatrix::from_condensed(vec![1.0, inf, inf, inf, inf, 1.0]).unwrap();
        let d = rips_persistence(&dist, &RipsParams::new(1).with_threshold(10.0)).unwrap();
        assert_eq!(d.in_dim(0).filter(|b| b.is_essential()).count(), 2);
    }

    #[test]
    fn square_diagram_is_field_independent() {
        // A torsion-free space: identical diagrams over every field.
        let s = 2.0f64.sqrt();
        let dist = DistanceMatrix::from_condensed(vec![1.0, s, 1.0, 1.0, s, 1.0]).unwrap();
        let base = rips_persistence(&dist, &RipsParams::new(1)).unwrap();
        for p in [3u32, 5, 7, 13] {
            let mut params = RipsParams::new(1);
            params.modulus = p;
            let d = rips_persistence(&dist, &params).unwrap();
            assert_eq!(d.bars, base.bars, "diagram differs at p = {p}");
        }
    }

    #[test]
    fn invalid_modulus_is_rejected() {
        let dist = DistanceMatrix::from_condensed(vec![1.0]).unwrap();
        for bad in [0u32, 1, 4, 6, 9, 32768, 32770] {
            let mut params = RipsParams::new(1);
            params.modulus = bad;
            assert!(
                rips_persistence(&dist, &params).is_err(),
                "modulus {bad} must be rejected"
            );
        }
    }
}
