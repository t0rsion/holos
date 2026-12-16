//! Source-bound persistent-class and circular-coordinate producers.

use serde_json::{Value, json};

use crate::{
    CertificateLimits, CircularCoordinateParams, PersistentClass, PersistentClassArtifact,
    PersistentCoordinateArtifact, RipsParams, SparseDistanceMatrix,
};

use super::args::{PersistentCircularCli, PersistentClassCli};
use super::circular_input::read_integral_lift;
use super::class_record::read_persistent_class;
use super::input::{encode_phase_bytes, invalid_input, read_persistent_input};
use super::output::{OutputSet, validate_output_paths};

pub(super) fn run_persistent_class(cli: PersistentClassCli) -> crate::Result<()> {
    validate_output_paths(
        "persistent",
        std::iter::once(cli.input.as_path()).chain(cli.class_spaces.as_deref()),
        &[
            ("artifact", Some(cli.output.as_path())),
            ("record", cli.record.as_deref()),
        ],
    )?;
    let limits = certificate_limits(cli.max_artifact_bytes);
    cli.source.validate(limits.max_vertices)?;
    let (graph, threshold) = read_persistent_input(&cli, limits)?;
    let artifact = build_persistent_class(&graph, threshold, &cli, limits)?;
    write_class_outputs(&cli, &artifact, limits)?;
    println!(
        "wrote HOLOSPC class {} with {} cycle terms and {} chain terms to {}",
        artifact.class().id,
        artifact.cycle().len(),
        artifact.bounding_chain().len(),
        cli.output.display()
    );
    Ok(())
}

pub(super) fn run_persistent_circular(cli: PersistentCircularCli) -> crate::Result<()> {
    let selection = &cli.selection;
    validate_output_paths(
        "persistent",
        std::iter::once(selection.input.as_path())
            .chain(cli.integral_lift.as_deref())
            .chain(selection.class_spaces.as_deref()),
        &[
            ("artifact", Some(selection.output.as_path())),
            ("record", selection.record.as_deref()),
            ("phase", cli.phases.as_deref()),
        ],
    )?;
    let limits = certificate_limits(selection.max_artifact_bytes);
    selection.source.validate(limits.max_vertices)?;
    let artifact = build_persistent_coordinate(&cli, limits)?;
    write_coordinate_outputs(&cli, &artifact, limits)?;
    println!(
        "wrote HOLOSPH coordinate on {} vertices with {} lift terms to {}",
        artifact.source().len(),
        artifact.integral().len(),
        selection.output.display()
    );
    Ok(())
}

fn write_class_outputs(
    cli: &PersistentClassCli,
    artifact: &PersistentClassArtifact,
    limits: CertificateLimits,
) -> crate::Result<()> {
    let bytes = artifact.encode(limits).map_err(invalid_input)?;
    let mut outputs = OutputSet::default();
    outputs.stage(&cli.output, &bytes)?;
    if let Some(path) = &cli.record {
        outputs.stage(
            path,
            &encode_record(class_record(artifact, bytes.len()), cli.max_artifact_bytes)?,
        )?;
    }
    outputs.publish()
}

fn write_coordinate_outputs(
    cli: &PersistentCircularCli,
    artifact: &PersistentCoordinateArtifact,
    limits: CertificateLimits,
) -> crate::Result<()> {
    let selection = &cli.selection;
    let bytes = artifact.encode(limits).map_err(invalid_input)?;
    let mut outputs = OutputSet::default();
    outputs.stage(&selection.output, &bytes)?;
    if let Some(path) = &cli.phases {
        outputs.stage(
            path,
            &encode_phase_bytes(artifact.phase(), limits.max_bytes)?,
        )?;
    }
    if let Some(path) = &selection.record {
        outputs.stage(
            path,
            &encode_record(coordinate_record(artifact, bytes.len()), limits.max_bytes)?,
        )?;
    }
    outputs.publish()
}

fn build_persistent_class(
    graph: &SparseDistanceMatrix,
    threshold: Option<f64>,
    cli: &PersistentClassCli,
    limits: CertificateLimits,
) -> crate::Result<PersistentClassArtifact> {
    let selected = cli
        .class_spaces
        .as_deref()
        .map(|path| read_persistent_class(path, cli.space, cli.basis, limits.max_bytes))
        .transpose()?;
    let modulus = match &selected {
        None => cli.modulus.unwrap_or(47),
        Some(class) => {
            if let Some(p) = cli.modulus.filter(|&p| p != class.cocycle.modulus) {
                return Err(invalid_input(format!(
                    "selected class uses modulus {}, but --modulus is {p}",
                    class.cocycle.modulus
                )));
            }
            class.cocycle.modulus
        }
    };
    let mut params = RipsParams::new(1)
        .with_modulus(modulus)
        .with_threads(cli.threads);
    params.threshold = threshold;
    match selected {
        Some(class) => {
            PersistentClassArtifact::build_selected(graph, &params, &class, Some(cli.space), limits)
        }
        None => PersistentClassArtifact::build(graph, &params, cli.space, cli.basis, limits),
    }
    .map_err(invalid_input)
}

fn build_persistent_coordinate(
    cli: &PersistentCircularCli,
    limits: CertificateLimits,
) -> crate::Result<PersistentCoordinateArtifact> {
    let (graph, threshold) = read_persistent_input(&cli.selection, limits)?;
    let lift = cli
        .integral_lift
        .as_deref()
        .map(|path| read_integral_lift(path, limits.max_bytes, graph.len()))
        .transpose()?;
    let class = build_persistent_class(&graph, threshold, &cli.selection, limits)?;
    let params = CircularCoordinateParams {
        tolerance: cli.tolerance,
        max_iterations: cli.max_iterations,
        cohomology: crate::CohomologyLimits::default(),
    };
    PersistentCoordinateArtifact::build(&class, params, lift.as_deref())
}

fn certificate_limits(maximum: usize) -> CertificateLimits {
    CertificateLimits {
        max_bytes: maximum,
        ..CertificateLimits::default()
    }
}

fn encode_record(value: Value, maximum: usize) -> crate::Result<Vec<u8>> {
    let mut bytes = serde_json::to_vec_pretty(&value).map_err(|error| {
        crate::Error::InvalidInput(format!("cannot encode persistent workflow record: {error}"))
    })?;
    bytes.push(b'\n');
    if bytes.len() > maximum {
        return Err(crate::Error::InvalidInput(format!(
            "persistent workflow record has {} bytes, above the limit {}",
            bytes.len(),
            maximum
        )));
    }
    Ok(bytes)
}

fn class_record(artifact: &PersistentClassArtifact, bytes: usize) -> Value {
    let class = artifact.class();
    json!({
        "format": "holos-persistent-class-v1",
        "artifact_bytes": bytes,
        "interval": interval_record(class),
        "class": {
            "group_id": class.group_id.to_string(),
            "class_id": class.id.to_string(),
            "basis_index": class.basis_index,
            "modulus": class.cocycle.modulus,
            "scale": class.cocycle.scale,
            "cocycle": class
                .cocycle
                .terms
                .iter()
                .map(|term| json!([term.u, term.v, term.coefficient]))
                .collect::<Vec<_>>(),
        },
        "critical_pair": {
            "birth": artifact.critical_pair().birth.vertices,
            "death": artifact
                .critical_pair()
                .death
                .as_ref()
                .map(|simplex| simplex.vertices.clone()),
        },
        "cycle": artifact
            .cycle()
            .iter()
            .map(|term| json!([term.u, term.v, term.coefficient]))
            .collect::<Vec<_>>(),
        "bounding_chain": artifact
            .bounding_chain()
            .iter()
            .map(|term| json!([term.vertices, term.coefficient]))
            .collect::<Vec<_>>(),
    })
}

fn coordinate_record(artifact: &PersistentCoordinateArtifact, bytes: usize) -> Value {
    let mut record = class_record(artifact.class_artifact(), bytes);
    record["format"] = json!("holos-persistent-coordinate-v1");
    record["coordinate"] = json!({
        "field_multiplier": artifact.field_multiplier(),
        "divisibility": artifact.divisibility(),
        "relative_residual": artifact.relative_residual(),
        "iterations": artifact.iterations(),
        "phase": artifact.phase(),
    });
    record
}

fn interval_record(class: &PersistentClass) -> Value {
    json!({
        "dimension": class.interval.dim,
        "birth": class.interval.birth,
        "death": class.interval.death.is_finite().then_some(class.interval.death),
    })
}
