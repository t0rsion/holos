use crate::SparseDistanceMatrix;

/// One removed edge: endpoints, original value, pass number, and the
/// piecewise witness function.
#[derive(Debug, Clone, PartialEq)]
pub struct RemovalStep {
    pub(super) u: usize,
    pub(super) v: usize,
    pub(super) value: f64,
    pub(super) pass: usize,
    pub(super) witnesses: Vec<(f64, usize)>,
}

impl RemovalStep {
    /// Original endpoints, smaller index first.
    pub fn edge(&self) -> (usize, usize) {
        (self.u, self.v)
    }

    /// Original edge value, preserved bit for bit.
    pub fn value(&self) -> f64 {
        self.value
    }

    /// The 1-based pass of the removal.
    pub fn pass(&self) -> usize {
        self.pass
    }

    /// Witness segments as `(start value, apex vertex)`. Segment `i` covers
    /// scales from its start value up to the next segment's start; the last
    /// segment covers through the terminal level. The first start value is
    /// the edge value.
    pub fn witnesses(&self) -> &[(f64, usize)] {
        &self.witnesses
    }
}

/// Replayable record of one collapse run.
///
/// The certificate plus the collapsed matrix reconstruct the thresholded
/// input. The certificate is not a chain map and does not transport
/// representatives.
#[derive(Debug, Clone, PartialEq)]
pub struct CollapseCertificate {
    pub(super) algorithm_version: u32,
    pub(super) vertex_count: usize,
    pub(super) requested_threshold: Option<f64>,
    pub(super) terminal_level: f64,
    pub(super) input_edge_count: usize,
    pub(super) output_edge_count: usize,
    pub(super) steps: Vec<RemovalStep>,
}

impl CollapseCertificate {
    /// Version of the collapse scheme that produced this certificate.
    pub fn algorithm_version(&self) -> u32 {
        self.algorithm_version
    }

    /// Number of vertices in the input.
    pub fn vertex_count(&self) -> usize {
        self.vertex_count
    }

    /// The threshold the caller passed, verbatim.
    pub fn requested_threshold(&self) -> Option<f64> {
        self.requested_threshold
    }

    /// Terminal filtration level: the resolved threshold if finite,
    /// otherwise the largest finite edge value.
    pub fn terminal_level(&self) -> f64 {
        self.terminal_level
    }

    /// Edges in the thresholded input.
    pub fn input_edge_count(&self) -> usize {
        self.input_edge_count
    }

    /// Edges that survived the collapse.
    pub fn output_edge_count(&self) -> usize {
        self.output_edge_count
    }

    /// The removals, in execution order.
    pub fn steps(&self) -> &[RemovalStep] {
        &self.steps
    }
}

/// Counters from one collapse run.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[non_exhaustive]
pub struct CollapseStats {
    /// Edges in the thresholded input.
    pub input_edges: usize,
    /// Edges that survived.
    pub output_edges: usize,
    /// Edges removed.
    pub removed_edges: usize,
    /// Sweep passes executed, including the final pass that removes nothing.
    pub epochs: usize,
    /// Predicate evaluations.
    pub edge_tests: usize,
    /// Witness segments recorded across all removal steps.
    pub witness_segments: usize,
    /// Largest common-neighborhood size seen by the predicate.
    pub max_common_neighborhood: usize,
}

impl CollapseStats {
    /// Counters with `input_edges` set and every input edge still an output edge.
    pub(super) fn new(input_edges: usize) -> Self {
        CollapseStats {
            input_edges,
            output_edges: input_edges,
            ..Default::default()
        }
    }
}

/// Reduced graph, collapse certificate, and run counters.
///
/// The matrix is the input to [`crate::rips_persistence_sparse`]. The
/// reduction does not depend on modulus, homology dimension, optimization
/// toggles, or solver thread count.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct CollapsedRips {
    /// The reduced graph. Surviving edge values are the input values, bit
    /// for bit.
    pub matrix: SparseDistanceMatrix,
    /// Replayable proof of every removal.
    pub certificate: CollapseCertificate,
    /// Run counters.
    pub stats: CollapseStats,
}
