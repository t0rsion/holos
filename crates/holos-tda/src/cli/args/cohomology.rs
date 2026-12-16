//! Cohomology and circular-coordinate command arguments.

use std::path::PathBuf;

use clap::Args;

use super::GraphInput;

#[derive(Args)]
#[command(
    about = "Compute canonical fixed-scale cohomology and an optional exact relation",
    after_help = "With --homology-dim 1, use --cocycle FILE --basis N to export one cocycle. Pass the same graph, --at, and --modulus to holos circular."
)]
pub(crate) struct CohomologyCli {
    /// First input graph
    pub(crate) input: PathBuf,

    /// Optional second graph related through the common active subcomplex
    pub(crate) other: Option<PathBuf>,

    /// Fixed filtration scale
    #[arg(long = "at", value_name = "T", value_parser = super::parse_scale)]
    pub(crate) scale: f64,

    /// Cohomology dimension
    #[arg(long = "homology-dim", value_name = "D")]
    pub(crate) dimension: usize,

    /// Coefficient field Z/p; must be a prime below 32768
    #[arg(long, value_name = "P", default_value_t = 2)]
    pub(crate) modulus: u32,

    /// Write one H1 basis cocycle in Ripser orientation
    #[arg(long, value_name = "FILE", requires = "basis")]
    pub(crate) cocycle: Option<PathBuf>,

    /// Zero-based H1 basis position for --cocycle
    #[arg(long, value_name = "N", requires = "cocycle")]
    pub(crate) basis: Option<usize>,

    #[command(flatten)]
    pub(crate) source: GraphInput,

    /// Worker budget for input parsing
    #[arg(long, value_name = "N", default_value_t = 1)]
    pub(crate) threads: usize,
}

#[derive(Args)]
#[command(
    about = "Build and certify a class-aware circular coordinate",
    after_help = "COCYCLE contains `u v coefficient` rows in Ripser orientation. With --class, it is the JSON written by --representatives. --integral-lift accepts signed `u v coefficient` rows. Automatic lifting needs an odd prime; a supplied lift also supports modulus 2 without --continue-to. Check OUTPUT with: holos-check OUTPUT"
)]
pub(crate) struct CircularCli {
    /// Input graph
    pub(crate) input: PathBuf,

    /// Ripser-shaped H1 cocycle rows, or class-spaces JSON with --class
    pub(crate) cocycle: PathBuf,

    /// Output `HOLOSCC` artifact
    pub(crate) output: PathBuf,

    /// Fixed filtration scale. Required for raw cocycle rows. A class record
    /// carries its own scale
    #[arg(long = "at", value_name = "T", value_parser = super::parse_scale)]
    pub(crate) scale: Option<f64>,

    /// Coefficient field used to produce raw cocycle rows. Default 47. A
    /// class record carries its own field
    #[arg(long, value_name = "P")]
    pub(crate) modulus: Option<u32>,

    /// Checked integer cocycle rows for a supplied lift. Modulus 2 cannot use
    /// --continue-to.
    #[arg(long = "integral-lift", value_name = "FILE")]
    pub(crate) integral_lift: Option<PathBuf>,

    /// Zero-based class-space and basis positions in class-spaces JSON
    #[arg(long, value_names = ["SPACE", "BASIS"], num_args = 2)]
    pub(crate) class: Option<Vec<usize>>,

    /// Optional changed graph for conservative continuation
    #[arg(long = "continue-to", value_name = "GRAPH")]
    pub(crate) other: Option<PathBuf>,

    /// Write the first state's vertex phases
    #[arg(long, value_name = "FILE")]
    pub(crate) phases: Option<PathBuf>,

    /// Write continued phases when continuation is unique
    #[arg(long, value_name = "FILE", requires = "other")]
    pub(crate) continued_phases: Option<PathBuf>,

    /// Largest accepted relative normal-equation residual
    #[arg(long, value_name = "R", default_value_t = 1e-10)]
    pub(crate) tolerance: f64,

    /// Largest harmonic solver iteration count
    #[arg(long, value_name = "N", default_value_t = 10_000)]
    pub(crate) max_iterations: usize,

    #[command(flatten)]
    pub(crate) source: GraphInput,

    /// Worker budget for input parsing
    #[arg(long, value_name = "N", default_value_t = 1)]
    pub(crate) threads: usize,

    /// Largest accepted cocycle, class-record, or integral-lift file
    #[arg(long, value_name = "BYTES", default_value_t = 1usize << 30)]
    pub(crate) max_record_bytes: usize,
}
