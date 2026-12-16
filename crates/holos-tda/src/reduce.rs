//! The serial reduction engine: implicit persistent cohomology following
//! ripser (Bauer 2021). The engine uses the anti-transpose convention,
//! clearing, emergent and apparent pair shortcuts, lazy-cancellation heaps,
//! and on-demand regeneration of reducer columns. The edge order stores
//! both endpoints. Reduction columns use combinadic indices. The engine
//! never materializes a simplex list of dimension max_dim+1.
//!
//! Each reduction uses a read-only engine. A shared kernel takes `&self`
//! plus the buffers its caller owns, so the same methods drive this serial
//! path and the parallel one in [`crate::parallel`], where each worker owns
//! its own buffers. The implementation is split by construction, reduction,
//! pairing, and dimension-zero traversal responsibilities.

mod assembly;
mod bounded;
mod coboundary;
mod cutoff;
mod dim0;
mod engine;
mod lift;
mod links;
mod model;
mod pairing;
mod reduction;
#[cfg(test)]
mod reference;
mod sweep;
#[cfg(test)]
mod tests;
mod triangles;

pub(crate) use dim0::{EdgeKey, use_triangle_rows};
pub(crate) use model::{
    ApparentPair, ColumnScratch, Engine, H1Capture, H1Pairs, PairScratch, Pairing, Pivots,
    RawH1Class, RawH1Term,
};
