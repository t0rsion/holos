use std::collections::BinaryHeap;

use rustc_hash::{FxBuildHasher, FxHashMap};

use super::dim0::EdgeKey;
use crate::combinadic::BinomialTable;
use crate::distances::Distances;
use crate::field::{Coeffs, Entry, HeapEntry};
use crate::simplex::Simplex;
use crate::{Bar, RipsParams};

/// The pivot registry for one dimension: pivot coefficient and column
/// position, keyed by pivot index. Consumed as the clearing set of the next
/// dimension.
pub(crate) type Pivots = FxHashMap<u64, (u64, usize)>;

/// One term of an H1 cochain before its edge index is decoded.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct RawH1Term {
    pub(crate) simplex: Simplex,
    pub(crate) coefficient: u64,
}

/// One interval and the reduction column that represents it.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct RawH1Class {
    pub(crate) bar: Bar,
    pub(crate) scale: f64,
    pub(crate) birth: Simplex,
    pub(crate) death: Option<Simplex>,
    pub(crate) terms: Vec<RawH1Term>,
}

/// Either request makes the dimension-one reduction serial.
#[derive(Default)]
pub(crate) struct H1Capture<'a> {
    pub(crate) classes: Option<&'a mut Vec<RawH1Class>>,
    pub(crate) keep_pairs: bool,
}

/// The dim-1 reduction state that a homology pass needs.
///
/// `pivots` lists every (edge column, death triangle) pair, zero-persistence
/// pairs included. It is complete only when apparent pairs are off, because
/// an apparent pair never enters a column.
#[derive(Default)]
#[cfg_attr(test, derive(Debug, PartialEq))]
pub(crate) struct H1Pairs {
    /// Edge indexes of the dim-0 forest, retained with H1 pairs.
    pub(crate) tree_edges: Vec<u64>,
    /// The dim-1 columns in reduction order. Each closes a cycle in the
    /// dim-0 walk.
    pub(crate) columns: Vec<Simplex>,
    /// Death triangle index to (pivot coefficient, column position).
    pub(crate) pivots: Pivots,
}

/// Each worker reuses these buffers across columns. Only a finished
/// column can publish a pivot or a reduction vector.
#[derive(Default)]
pub(crate) struct ColumnScratch {
    pub(super) coboundary: BinaryHeap<HeapEntry>,
    pub(super) reduction: BinaryHeap<HeapEntry>,
    pub(super) vertices: Vec<usize>,
    pub(super) cofacet_vertices: Vec<usize>,
    pub(super) pairs: PairScratch,
    pub(super) terms: Vec<Entry>,
}

pub(super) enum Capture<'a> {
    None,
    H1(&'a mut Vec<RawH1Class>),
    EssentialZ2(std::slice::IterMut<'a, Vec<u64>>),
}

pub(super) struct SerialReduction<'a> {
    pub(super) pivots: Pivots,
    pub(super) entries: Vec<Entry>,
    pub(super) offsets: Vec<usize>,
    pub(super) work: ColumnScratch,
    pub(super) capture: Capture<'a>,
}

impl<'a> SerialReduction<'a> {
    pub(super) fn new(column_count: usize, capture: Capture<'a>) -> Self {
        Self {
            pivots: FxHashMap::with_capacity_and_hasher(column_count, FxBuildHasher),
            entries: Vec::new(),
            offsets: vec![0],
            work: ColumnScratch::default(),
            capture,
        }
    }
}

/// Each worker keeps the vertices of its apparent partners here.
#[derive(Default)]
pub(crate) struct PairScratch {
    pub(super) facet: Vec<usize>,
    pub(super) cofacet: Vec<usize>,
}

/// Which partner of a zero-apparent pair the caller asks for.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Pairing {
    /// The facet whose zero-apparent cofacet is the queried simplex.
    Facet,
    /// The cofacet whose zero-apparent facet is the queried simplex.
    Cofacet,
}

/// A confirmed zero-apparent pair, seen from the queried simplex. The
/// classifier returns it only after both halves of the test agree, so a
/// caller that holds one never repeats the test. The partner's vertex set
/// stays in the scratch the call was given.
#[derive(Clone, Copy)]
pub(crate) struct ApparentPair {
    /// The partner: the facet under [`Pairing::Facet`], the cofacet under
    /// [`Pairing::Cofacet`].
    pub(crate) other: Simplex,
    /// Position of the differing vertex in the larger of the two simplices.
    /// Under [`Pairing::Facet`] it is the boundary sign exponent.
    pub(crate) k: usize,
}

pub(crate) struct Engine<'a, C: Coeffs, D: Distances> {
    pub(crate) dist: &'a D,
    pub(crate) bt: BinomialTable,
    pub(crate) n: usize,
    /// The filtration threshold, with `+inf` replaced by `f64::MAX`. A
    /// diameter is in the complex exactly when it is at or below this value:
    /// `+inf` fails against `f64::MAX`, and no finite diameter exceeds it.
    pub(super) effective_threshold: f64,
    pub(crate) max_dim: usize,
    pub(crate) params: &'a RipsParams,
    pub(crate) ops: C,
    /// The parallel regions of the reduction share this pool.
    /// A serial reduction runs without one.
    pub(super) pool: Option<rayon::ThreadPool>,
    pub(super) triangle_rows: Vec<(f64, crate::adjacency::Rows)>,
    /// Minimum heap entry count for a sweep, including the next pivot.
    /// Zero lets every worker sweep. Later entries can still cancel.
    pub(super) min_sweep_entries: Option<usize>,
    /// Filtration order for the H1 sweep and H2 or H3 assembly.
    pub(super) edge_order: Option<Vec<EdgeKey>>,
}
