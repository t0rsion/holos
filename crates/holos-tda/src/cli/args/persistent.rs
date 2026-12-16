//! Arguments for source-bound persistent-class and circular-coordinate output.

use std::path::PathBuf;

use clap::Args;

use super::GraphInput;

#[derive(Args)]
#[command(
    about = "List H1 intervals and class IDs from --representatives JSON",
    after_help = "Pass the listed indices and --class-spaces FILE to persistent-class or persistent-circular with the same input and threshold. For automatic circular lifting, generate the records over an odd prime such as --modulus 47. Listing reads the records without checking the source graph."
)]
pub(crate) struct ListClassesCli {
    /// JSON file written by --representatives
    pub(crate) file: PathBuf,

    /// Byte limit for the JSON file
    #[arg(long, value_name = "BYTES", default_value_t = 1usize << 30)]
    pub(crate) max_artifact_bytes: usize,
}

#[derive(Args)]
#[command(
    about = "Certify one persistent H1 class",
    after_help = "Pass --class-spaces FILE to validate --space and --basis against JSON written by --representatives. Run holos-check OUTPUT to verify the class and its cycle."
)]
pub(crate) struct PersistentClassCli {
    /// Source graph in the selected input format
    pub(crate) input: PathBuf,

    /// Path for the checked artifact
    pub(crate) output: PathBuf,

    /// Index of the H1 interval space, starting at 0
    #[arg(long, value_name = "N")]
    pub(crate) space: usize,

    /// Basis index within the selected space, starting at 0
    #[arg(long, value_name = "N")]
    pub(crate) basis: usize,

    /// Check the selection against --representatives JSON. Run holos
    /// list-classes FILE to find the indices
    #[arg(long, value_name = "FILE")]
    pub(crate) class_spaces: Option<PathBuf>,

    /// Prime below 32768. Defaults to the selected class's modulus or 47
    #[arg(long, value_name = "P")]
    pub(crate) modulus: Option<u32>,

    /// Threshold for class selection. With --class-spaces, point clouds and
    /// lower-distance matrices default to the enclosing radius. Otherwise,
    /// selection uses all edges by default. The artifact binds every finite
    /// source edge, even above the threshold.
    #[arg(long, value_name = "T", value_parser = super::parse_scale)]
    pub(crate) threshold: Option<f64>,

    #[command(flatten)]
    pub(crate) source: GraphInput,

    /// Worker budget for input parsing and persistence reduction
    #[arg(long, value_name = "N", default_value_t = 1)]
    pub(crate) threads: usize,

    /// Byte limit for the artifact and for the class JSON input
    #[arg(long, value_name = "BYTES", default_value_t = 1usize << 30)]
    pub(crate) max_artifact_bytes: usize,

    /// Write a concise JSON summary
    #[arg(long, value_name = "FILE")]
    pub(crate) record: Option<PathBuf>,
}

#[derive(Args)]
#[command(
    about = "Build a checked circular coordinate for one persistent H1 class",
    after_help = "Run holos-check OUTPUT to verify the class and its coordinate."
)]
pub(crate) struct PersistentCircularCli {
    #[command(flatten)]
    pub(crate) selection: PersistentClassCli,

    /// Checked integer cocycle rows. This also supports modulus 2
    #[arg(long = "integral-lift", value_name = "FILE")]
    pub(crate) integral_lift: Option<PathBuf>,

    /// Write the coordinate phase sidecar
    #[arg(long, value_name = "FILE")]
    pub(crate) phases: Option<PathBuf>,

    /// Largest accepted relative normal-equation residual
    #[arg(long, value_name = "R", default_value_t = 1e-10)]
    pub(crate) tolerance: f64,

    /// Largest harmonic solver iteration count
    #[arg(long, value_name = "N", default_value_t = 10_000)]
    pub(crate) max_iterations: usize,
}
