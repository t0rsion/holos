//! Changes in Rips intervals under perturbations of the edge weights.

mod directional;
mod pairs;

pub use directional::{DirectionalBar, rips_directional_sparse};
pub use pairs::{EdgeBar, EdgeDiagram, rips_edge_pairs, rips_edge_pairs_sparse};

fn check_rank(rank: usize) -> crate::Result<()> {
    if rank as u64 > (1u64 << f64::MANTISSA_DIGITS) {
        return Err(crate::Error::InvalidInput(
            "too many distinct edge labels for exact f64 ranks".into(),
        ));
    }
    Ok(())
}
