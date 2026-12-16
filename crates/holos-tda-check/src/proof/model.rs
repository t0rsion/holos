use std::fmt;

/// Failure while decoding or checking a proof artifact.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ProofError {
    message: String,
}

impl ProofError {
    /// Construct an error for an external proof-object source.
    pub fn new(message: impl Into<String>) -> Self {
        Self {
            message: message.into(),
        }
    }

    /// Description of the violated proof rule.
    pub fn message(&self) -> &str {
        &self.message
    }
}

impl fmt::Display for ProofError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(formatter, "holos proof: {}", self.message)
    }
}

impl std::error::Error for ProofError {}

/// Limits for decoding and checking proof artifacts.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub struct ProofLimits {
    /// Largest accepted envelope in bytes.
    pub max_bytes: usize,
    /// Largest node count in a degree-Rips grid or one of its claims.
    pub max_nodes: usize,
    /// Largest accepted graph-state count in a circular artifact.
    pub max_snapshots: usize,
    /// Largest accepted vertex count in one graph or node.
    pub max_vertices: usize,
    /// Largest accepted total edge count.
    pub max_edges: usize,
    /// Largest accepted total triangle count.
    pub max_triangles: usize,
    /// Largest accepted total simplex count above dimension two.
    pub max_higher_simplices: usize,
    /// Largest homology dimension in an explicit-complex certificate.
    pub max_dimension: usize,
    /// Term limit for change of basis, cohomology incidence, and sparse proof data.
    /// Each count has its own budget.
    pub max_terms: usize,
    /// Largest number of cover maps in a degree-Rips grid.
    pub max_references: usize,
    /// Largest accepted total diagram bar count.
    pub max_bars: usize,
}

impl Default for ProofLimits {
    fn default() -> Self {
        Self {
            max_bytes: 1 << 30,
            max_nodes: 50_000_000,
            max_snapshots: 10_000_000,
            max_vertices: 1_000_000,
            max_edges: 200_000_000,
            max_triangles: 200_000_000,
            max_higher_simplices: 200_000_000,
            max_dimension: 8,
            max_terms: 400_000_000,
            max_references: 200_000_000,
            max_bars: 200_000_000,
        }
    }
}

/// One persistence interval in a checked diagram.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ProofBar {
    /// Homology dimension.
    pub dimension: usize,
    /// Birth value.
    pub birth: f64,
    /// Death value. An essential class has death = f64::INFINITY.
    pub death: f64,
}
