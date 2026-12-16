//! Command-line argument types and value conversions.

mod cohomology;
mod persistent;
mod verify;

pub(crate) use cohomology::*;
pub(crate) use persistent::*;
pub(crate) use verify::*;

use std::path::PathBuf;

use clap::{Args, Parser, ValueEnum};

use crate::io::OutputFormat;
use crate::{DenseStorage, Engine, GraphFactorization};

// Scalar representatives store either sign of zero as positive zero.
fn parse_scale(text: &str) -> Result<f64, std::num::ParseFloatError> {
    let value = text.parse::<f64>()?;
    Ok(if value == 0.0 { 0.0 } else { value })
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub(crate) enum InputFormat {
    PointCloud,
    LowerDistance,
    Sparse,
}

#[derive(Debug, Clone, Copy, Args)]
pub(crate) struct GraphInput {
    /// Input format. Use --format sparse for u v distance rows
    #[arg(long, value_enum)]
    pub(crate) format: Option<InputFormat>,

    /// Total vertices in each sparse input, including isolated vertices
    #[arg(long, value_name = "N")]
    pub(crate) vertex_count: Option<usize>,
}

const EXAMPLES: &str = "Input formats
  Holos reads .csv, .pts, and .xyz as points and other files as lower triangles.
  Use --format sparse for an edge list, even if the file ends in .csv.

Examples
  holos points.csv --output csv > bars.csv
  holos graph.txt --format sparse --vertex-count 6 --threshold 1.5
  holos points.csv --modulus 47 --representatives classes.json
  holos list-classes classes.json
  holos persistent-class points.csv class.hpc --class-spaces classes.json --space 0 --basis 0
  holos-check class.hpc
  holos-check class.hpc --emit cocycle
  holos max-vertices --dim 2 --modulus 2";

#[derive(Debug, Args)]
#[command(
    about = "Print the largest vertex count that fits the simplex index",
    after_help = "This bound covers simplex-index capacity only. It does not estimate memory or running time."
)]
pub(crate) struct MaxVerticesCli {
    /// Highest homology dimension
    #[arg(long, value_name = "D", default_value_t = 1)]
    pub(crate) dim: usize,

    /// Prime coefficient modulus below 32768
    #[arg(long, value_name = "P", default_value_t = 2)]
    pub(crate) modulus: u32,
}

#[derive(Debug, Args)]
#[command(
    about = "Compute a diagram and certify an explicit filtered complex",
    after_help = "Give each simplex as a grade followed by increasing vertex labels. Separate fields with spaces. Include every face. Lines starting with # are comments. The proof stores simplices through dimension D + 1."
)]
pub(crate) struct ExplicitCli {
    /// Read one simplex per row, for example 1.5 0 2 3
    pub(crate) input: PathBuf,

    /// Write the explicit persistence certificate
    pub(crate) artifact: PathBuf,

    /// Highest homology dimension
    #[arg(long, value_name = "D", default_value_t = 1)]
    pub(crate) dim: usize,

    /// Prime coefficient modulus below 32768
    #[arg(long, value_name = "P", default_value_t = 2)]
    pub(crate) modulus: u32,

    /// Diagram format on stdout (ripser, csv)
    #[arg(long, value_enum, hide_possible_values = true, default_value_t = OutputFormat::Ripser)]
    pub(crate) output: OutputFormat,
}

#[derive(Parser)]
#[command(
    name = "holos",
    version = concat!(env!("CARGO_PKG_VERSION"), " (", env!("HOLOS_GIT_HASH"), ", ", env!("HOLOS_BUILD_PROFILE"), ")"),
    propagate_version = true,
    args_conflicts_with_subcommands = true,
    subcommand_negates_reqs = true,
    arg_required_else_help = true,
    about = "Compute Vietoris-Rips persistence over a prime field",
    after_help = EXAMPLES
)]
pub(crate) struct Cli {
    /// Point cloud, lower triangle, or sparse edge list
    pub(crate) input: PathBuf,

    #[command(flatten)]
    pub(crate) source: GraphInput,

    /// Compute homology up to this dimension
    #[arg(long, value_name = "D", default_value_t = 1)]
    pub(crate) dim: usize,

    /// Maximum edge length. Defaults to the enclosing radius or all sparse edges
    #[arg(long, value_name = "T")]
    pub(crate) threshold: Option<f64>,

    /// Prime coefficient modulus below 32768
    #[arg(long, value_name = "P", default_value_t = 2)]
    pub(crate) modulus: u32,

    /// Workers for parsing and reduction
    #[arg(
        long,
        value_name = "N",
        default_value_t = 1,
        help_heading = "Execution"
    )]
    pub(crate) threads: usize,

    /// Collapse dominated edges and report statistics on stderr
    #[arg(long, help_heading = "Execution")]
    pub(crate) collapse_edges: bool,

    /// Write the graph and proof from --collapse-edges
    #[arg(long, value_name = "FILE", help_heading = "Output")]
    pub(crate) collapse_certificate: Option<PathBuf>,

    /// Write one H1 cycle per bar as JSON. Can combine with --representatives.
    /// Does not support --collapse-edges.
    #[arg(long, value_name = "FILE", help_heading = "Output")]
    pub(crate) cycles: Option<PathBuf>,

    /// Write stable H1 classes and cocycles as JSON
    #[arg(long, value_name = "FILE", help_heading = "Output")]
    pub(crate) representatives: Option<PathBuf>,

    /// Engine for dense input (auto, dense, sparse)
    #[arg(long, value_enum, hide_possible_values = true, value_name = "ENGINE", default_value_t = Engine::Auto, help_heading = "Execution")]
    pub(crate) engine: Engine,

    /// Dense storage (auto, compact, or square). Square adds
    /// a full matrix and bypasses the automatic memory budget.
    #[arg(long, value_enum, hide_possible_values = true, value_name = "FORM", default_value_t = DenseStorage::Auto, help_heading = "Execution")]
    pub(crate) dense_storage: DenseStorage,

    /// Split a sparse graph into biconnected blocks (off, auto, force)
    #[arg(
        long,
        value_enum,
        hide_possible_values = true,
        value_name = "MODE",
        default_value_t = GraphFactorization::Off,
        help_heading = "Execution"
    )]
    pub(crate) factorization: GraphFactorization,

    /// Diagram format on stdout (ripser, csv)
    #[arg(long, value_enum, hide_possible_values = true, default_value_t = OutputFormat::Ripser, help_heading = "Output")]
    pub(crate) output: OutputFormat,

    #[arg(long, hide = true)]
    pub(crate) no_emergent_pairs: bool,

    #[arg(long, hide = true)]
    pub(crate) no_apparent_pairs: bool,

    #[arg(long, hide = true)]
    pub(crate) no_adjacency_rows: bool,

    #[arg(long, hide = true)]
    pub(crate) no_clearing: bool,
}
