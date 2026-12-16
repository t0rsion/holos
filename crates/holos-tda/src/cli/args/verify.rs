//! Artifact verification command arguments.

use std::path::PathBuf;

use clap::Args;

use super::GraphInput;

#[derive(Args)]
#[command(about = "Verify a collapse artifact against its input")]
pub(crate) struct VerifyCli {
    /// Original point cloud, lower-distance matrix, or sparse triplets
    pub(crate) input: PathBuf,

    /// Collapse artifact written by --collapse-certificate
    pub(crate) artifact: PathBuf,

    #[command(flatten)]
    pub(crate) source: GraphInput,

    /// Filtration threshold used for the collapse
    #[arg(long, value_name = "T")]
    pub(crate) threshold: Option<f64>,

    /// Worker threads for parsing the original input
    #[arg(long, value_name = "N", default_value_t = 1)]
    pub(crate) threads: usize,

    /// Largest artifact accepted in bytes. Reads at most one extra byte
    #[arg(long, value_name = "BYTES", default_value_t = 1usize << 30)]
    pub(crate) max_artifact_bytes: usize,
}
