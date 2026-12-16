//! Verification workflow for collapse artifacts.

use crate::collapse::verify::{verify_dense_artifact, verify_sparse_artifact};
use crate::collapse::wire::{CollapseArtifact, DecodeLimits};
use crate::io;
use crate::{DistanceMatrix, PointCloudGraph, PointCloudParams};

use super::args::{InputFormat, VerifyCli};
use super::input::{invalid_input, read_bounded_artifact};

pub(super) fn run_verify(cli: VerifyCli) -> crate::Result<()> {
    let limits = DecodeLimits {
        max_bytes: cli.max_artifact_bytes,
        ..DecodeLimits::default()
    };
    cli.source.validate(limits.max_vertices)?;
    let bytes = read_bounded_artifact(&cli.artifact, cli.max_artifact_bytes, "collapse artifact")?;
    let artifact = CollapseArtifact::decode(&bytes, limits).map_err(invalid_input)?;
    if cli
        .source
        .vertex_count
        .is_some_and(|n| n != artifact.matrix().len())
    {
        return Err(invalid_input(
            "--vertex-count differs from the collapse artifact",
        ));
    }
    verify_collapse_input(&cli, &artifact)?;
    report_verified_collapse(&artifact);
    Ok(())
}

fn verify_collapse_input(cli: &VerifyCli, artifact: &CollapseArtifact) -> crate::Result<()> {
    match cli.source.format(&cli.input) {
        InputFormat::Sparse => {
            let matrix =
                cli.source
                    .read_sparse(&cli.input, cli.threads, artifact.matrix().len())?;
            verify_sparse_artifact(&matrix, cli.threshold, artifact).map_err(invalid_input)
        }
        InputFormat::PointCloud => {
            let cloud = io::read_flat_point_cloud(&cli.input, cli.threads.max(1))?;
            if let Some(threshold) = cli.threshold {
                let graph = PointCloudGraph::from_cloud(
                    &cloud,
                    PointCloudParams::new(threshold).with_threads(cli.threads),
                )?;
                verify_sparse_artifact(graph.matrix(), Some(threshold), artifact)
                    .map_err(invalid_input)
            } else {
                let matrix = DistanceMatrix::from_cloud(&cloud, cli.threads)?;
                verify_dense_artifact(&matrix, None, artifact).map_err(invalid_input)
            }
        }
        InputFormat::LowerDistance => {
            let matrix = io::read_lower_distance_matrix(&cli.input, cli.threads.max(1))?;
            verify_dense_artifact(&matrix, cli.threshold, artifact).map_err(invalid_input)
        }
    }
}

fn report_verified_collapse(artifact: &CollapseArtifact) {
    println!(
        "verified collapse artifact: algorithm version {}, {} removals",
        artifact.certificate().algorithm_version(),
        artifact.certificate().steps().len()
    );
}
