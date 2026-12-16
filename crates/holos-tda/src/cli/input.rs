//! Input parsing and bounded reads.

use std::fmt::Write as _;
use std::path::Path;

use crate::distances::LowerTriangle;
use crate::io;
use crate::{
    DistanceMatrix, PersistentClassArtifact, PointCloudGraph, PointCloudParams,
    SparseDistanceMatrix,
};

use super::args::{GraphInput, InputFormat, PersistentClassCli};

impl GraphInput {
    pub(super) fn validate(self, max_vertices: usize) -> crate::Result<()> {
        if let Some(n) = self.vertex_count {
            if self.format != Some(InputFormat::Sparse) {
                return Err(invalid_input("--vertex-count requires --format sparse"));
            }
            if n > max_vertices {
                return Err(invalid_input(format!(
                    "--vertex-count {n} exceeds the limit of {max_vertices} vertices"
                )));
            }
        }
        Ok(())
    }

    pub(super) fn format(self, path: &Path) -> InputFormat {
        self.format.unwrap_or_else(|| infer_format(path))
    }

    pub(super) fn read_sparse(
        self,
        path: &Path,
        threads: usize,
        max_vertices: usize,
    ) -> crate::Result<SparseDistanceMatrix> {
        let (n, triplets) =
            io::read_sparse_entries(path, threads.max(1), self.vertex_count, max_vertices)?;
        SparseDistanceMatrix::from_triplets(n, &triplets)
    }
}

fn infer_format(path: &Path) -> InputFormat {
    match path.extension().and_then(|e| e.to_str()) {
        Some(ext)
            if ["csv", "pts", "xyz"]
                .iter()
                .any(|k| ext.eq_ignore_ascii_case(k)) =>
        {
            InputFormat::PointCloud
        }
        _ => InputFormat::LowerDistance,
    }
}

pub(crate) fn read_bounded_artifact(
    path: &Path,
    maximum: usize,
    label: &str,
) -> crate::Result<Vec<u8>> {
    use std::io::Read;

    let file = std::fs::File::open(path).map_err(|error| {
        crate::Error::Io(format!("cannot open {label} {}: {error}", path.display()))
    })?;
    let read_limit = u64::try_from(maximum).unwrap_or(u64::MAX).saturating_add(1);
    let mut bytes = Vec::new();
    file.take(read_limit)
        .read_to_end(&mut bytes)
        .map_err(|error| {
            crate::Error::Io(format!("cannot read {label} {}: {error}", path.display()))
        })?;
    if bytes.len() > maximum {
        return Err(crate::Error::InvalidInput(format!(
            "{label} has at least {} bytes, above the limit {}",
            bytes.len(),
            maximum
        )));
    }
    Ok(bytes)
}

pub(crate) fn invalid_input(error: impl std::fmt::Display) -> crate::Error {
    crate::Error::InvalidInput(error.to_string())
}

pub(super) fn data_lines(text: &str) -> impl Iterator<Item = (usize, &str)> {
    text.lines().enumerate().filter_map(|(index, line)| {
        let data = line.split('#').next()?.trim();
        (!data.is_empty()).then_some((index + 1, data))
    })
}

pub(crate) fn read_proof_input(
    input: &Path,
    source: GraphInput,
    threads: usize,
    threshold: Option<f64>,
    max_vertices: usize,
) -> crate::Result<SparseDistanceMatrix> {
    let threads = threads.max(1);
    match source.format(input) {
        InputFormat::Sparse => source.read_sparse(input, threads, max_vertices),
        InputFormat::PointCloud => {
            let cloud = io::read_flat_point_cloud(input, threads)?;
            check_vertices(cloud.len(), max_vertices)?;
            if let Some(threshold) = threshold {
                PointCloudGraph::from_cloud(
                    &cloud,
                    PointCloudParams::new(threshold).with_threads(threads),
                )
                .map(PointCloudGraph::into_matrix)
            } else {
                let dense = DistanceMatrix::from_cloud(&cloud, threads)?;
                dense.to_sparse_at(dense.enclosing_radius())
            }
        }
        InputFormat::LowerDistance => {
            let lower = io::read_lower(input, threads, threshold)?;
            check_vertices(lower.len(), max_vertices)?;
            lower_graph(lower, threshold)
        }
    }
}

fn check_vertices(count: usize, maximum: usize) -> crate::Result<()> {
    if count > maximum {
        return Err(invalid_input(format!(
            "input has {count} vertices, above the limit {maximum}"
        )));
    }
    Ok(())
}

fn lower_graph(
    input: io::LowerInput,
    threshold: Option<f64>,
) -> crate::Result<SparseDistanceMatrix> {
    match input {
        io::LowerInput::Full(dense) => {
            dense.to_sparse_at(threshold.unwrap_or_else(|| dense.enclosing_radius()))
        }
        io::LowerInput::Packed(matrix) => matrix.into_graph(),
    }
}

pub(crate) fn read_persistent_input(
    cli: &PersistentClassCli,
    limits: crate::CertificateLimits,
) -> crate::Result<(SparseDistanceMatrix, Option<f64>)> {
    let mut params = crate::RipsParams::new(1).with_modulus(cli.modulus.unwrap_or(47));
    params.threshold = cli.threshold;
    PersistentClassArtifact::check_parameters(&params, limits)?;
    let format = cli.source.format(&cli.input);
    let radius = format != InputFormat::Sparse && cli.class_spaces.is_some();
    let stored = cli.threshold.is_some() || radius;
    let graph = persistent_source(cli, format, stored, limits)?;
    let threshold = cli
        .threshold
        .or_else(|| radius.then(|| graph.enclosing_radius()));
    Ok((graph, threshold))
}

fn persistent_source(
    cli: &PersistentClassCli,
    format: InputFormat,
    stored: bool,
    limits: crate::CertificateLimits,
) -> crate::Result<SparseDistanceMatrix> {
    let threads = cli.threads.max(1);
    match format {
        InputFormat::Sparse => {
            let (n, rows) = io::read_sparse_entries(
                &cli.input,
                threads,
                cli.source.vertex_count,
                limits.max_vertices,
            )?;
            PersistentClassArtifact::sparse_source(n, rows, stored, limits)
        }
        InputFormat::PointCloud => {
            let cloud = io::read_flat_point_cloud(&cli.input, threads)?;
            PersistentClassArtifact::point_source(
                cloud.data(),
                cloud.dimensions(),
                threads,
                stored,
                limits,
            )
        }
        InputFormat::LowerDistance => match io::read_lower(&cli.input, threads, Some(f64::MAX))? {
            io::LowerInput::Full(dense) => {
                PersistentClassArtifact::distance_source(&dense, stored, limits)
            }
            io::LowerInput::Packed(matrix) => {
                PersistentClassArtifact::check_source_size(
                    matrix.len(),
                    matrix.num_edges(),
                    stored,
                    limits,
                )?;
                matrix.into_graph()
            }
        },
    }
}

pub(crate) fn read_circular_cocycle(
    path: &Path,
    modulus: u32,
    maximum_bytes: usize,
) -> crate::Result<Vec<(usize, usize, u32)>> {
    let bytes = read_bounded_artifact(path, maximum_bytes, "circular cocycle")?;
    let text = std::str::from_utf8(&bytes)
        .map_err(|error| crate::Error::InvalidInput(format!("cocycle is not UTF-8: {error}")))?;
    let mut terms = Vec::new();
    for (line_number, line) in data_lines(text) {
        let fields = line
            .split(|character: char| character.is_ascii_whitespace() || character == ',')
            .filter(|field| !field.is_empty())
            .collect::<Vec<_>>();
        if fields.len() != 3 {
            return Err(crate::Error::InvalidInput(format!(
                "{}:{}: expected u v coefficient",
                path.display(),
                line_number
            )));
        }
        let u = fields[0].parse::<usize>().map_err(|error| {
            crate::Error::InvalidInput(format!(
                "{}:{}: invalid first endpoint: {error}",
                path.display(),
                line_number
            ))
        })?;
        let v = fields[1].parse::<usize>().map_err(|error| {
            crate::Error::InvalidInput(format!(
                "{}:{}: invalid second endpoint: {error}",
                path.display(),
                line_number
            ))
        })?;
        let coefficient = fields[2].parse::<i64>().map_err(|error| {
            crate::Error::InvalidInput(format!(
                "{}:{}: invalid coefficient: {error}",
                path.display(),
                line_number
            ))
        })?;
        if modulus == 0 {
            return Err(crate::Error::InvalidInput(
                "circular modulus must be positive".into(),
            ));
        }
        terms.push((u, v, coefficient.rem_euclid(i64::from(modulus)) as u32));
    }
    Ok(terms)
}

pub(super) fn encode_phase_bytes(phases: &[f64], maximum: usize) -> crate::Result<Vec<u8>> {
    let mut output = String::new();
    for (vertex, phase) in phases.iter().enumerate() {
        writeln!(output, "{vertex} {phase}").expect("writing to a string cannot fail");
        if output.len() > maximum {
            return Err(crate::Error::InvalidInput(format!(
                "persistent coordinate phases exceed the byte limit {maximum}"
            )));
        }
    }
    Ok(output.into_bytes())
}
