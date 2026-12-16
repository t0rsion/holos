use super::super::{CollapseCertificate, RemovalStep};
use super::model::{ArtifactError, CollapseArtifact};
use super::primitives::put_optional_f64;
use super::{F64_BITS_CODEC, MAGIC, WIRE_VERSION};
use crate::wire::{put_f64, put_u16, put_u32, put_usize};

pub(super) fn encode_header(
    out: &mut Vec<u8>,
    artifact: &CollapseArtifact,
    output_count: usize,
) -> Result<(), ArtifactError> {
    if artifact.certificate.algorithm_version() != 1 {
        return Err(ArtifactError::new(format!(
            "unknown algorithm version {}",
            artifact.certificate.algorithm_version()
        )));
    }
    encode_prefix(out);
    encode_metadata_prefix(out, &artifact.certificate);
    encode_graph_counts(out, &artifact.certificate)?;
    out.extend_from_slice(&artifact.input_digest);
    out.extend_from_slice(&artifact.output_digest);
    put_usize(out, artifact.certificate.steps().len(), "step count")?;
    Ok(put_usize(out, output_count, "output edge count")?)
}

fn encode_prefix(out: &mut Vec<u8>) {
    out.extend_from_slice(MAGIC);
    put_u16(out, WIRE_VERSION);
    out.push(F64_BITS_CODEC);
}

fn encode_metadata_prefix(out: &mut Vec<u8>, certificate: &CollapseCertificate) {
    put_u32(out, certificate.algorithm_version());
    put_optional_f64(out, certificate.requested_threshold());
    put_f64(out, certificate.terminal_level());
}

fn encode_graph_counts(
    out: &mut Vec<u8>,
    certificate: &CollapseCertificate,
) -> Result<(), ArtifactError> {
    put_usize(out, certificate.vertex_count(), "vertex count")?;
    put_usize(out, certificate.input_edge_count(), "input edge count")?;
    Ok(put_usize(
        out,
        certificate.output_edge_count(),
        "output edge count",
    )?)
}

pub(super) fn encode_output_edges(
    out: &mut Vec<u8>,
    edges: &[(usize, usize, f64)],
) -> Result<(), ArtifactError> {
    for &(u, v, value) in edges {
        put_usize(out, u, "edge endpoint")?;
        put_usize(out, v, "edge endpoint")?;
        put_f64(out, value);
    }
    Ok(())
}

pub(super) fn encode_steps(out: &mut Vec<u8>, steps: &[RemovalStep]) -> Result<(), ArtifactError> {
    for step in steps {
        encode_step(out, step)?;
    }
    Ok(())
}

fn encode_step(out: &mut Vec<u8>, step: &RemovalStep) -> Result<(), ArtifactError> {
    let (u, v) = step.edge();
    put_usize(out, u, "step endpoint")?;
    put_usize(out, v, "step endpoint")?;
    put_f64(out, step.value());
    put_usize(out, step.pass(), "pass")?;
    encode_witnesses(out, step.witnesses())
}

fn encode_witnesses(out: &mut Vec<u8>, witnesses: &[(f64, usize)]) -> Result<(), ArtifactError> {
    put_usize(out, witnesses.len(), "witness count")?;
    for &(start, apex) in witnesses {
        put_f64(out, start);
        put_usize(out, apex, "witness apex")?;
    }
    Ok(())
}
