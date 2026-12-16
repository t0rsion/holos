use std::path::{Path, PathBuf};

use crate::{
    Bigrade, BipersistenceArtifact, BipersistenceArtifactLimits, BipersistenceLimits,
    BipersistenceModule, BipersistenceRectangle, BipersistenceRegion, BipersistenceTerm,
    CircularCoordinateParams, CochainTerm, Error, Result,
};

use super::super::input::read_bounded_artifact;
use super::super::output::validate_output_paths;
use super::super::read_circular_cocycle;
use super::BipersistenceCli;

pub(super) fn validate_options(cli: &BipersistenceCli) -> Result<BipersistenceArtifactLimits> {
    validate_output_paths(
        "bipersistence",
        std::iter::once(cli.input.as_path())
            .chain(cli.regions.iter().map(PathBuf::as_path))
            .chain(
                cli.class_cocycles
                    .chunks_exact(3)
                    .map(|args| Path::new(&args[2])),
            ),
        &[
            ("artifact", cli.output.as_deref()),
            ("report", cli.report.as_deref()),
        ],
    )?;
    let limits = BipersistenceArtifactLimits {
        max_bytes: cli.max_artifact_bytes,
        max_coordinate_bytes: cli.max_artifact_bytes,
        module: BipersistenceLimits {
            max_nodes: cli.max_nodes,
            ..BipersistenceLimits::default()
        },
        ..BipersistenceArtifactLimits::default()
    };
    if !cli.reopen {
        crate::solver::validate_modulus(cli.modulus)?;
        cli.source
            .validate(limits.bifiltration.complex.max_vertices)?;
    }
    Ok(limits)
}

pub(super) fn reopen(
    path: &Path,
    limits: BipersistenceArtifactLimits,
) -> Result<(BipersistenceArtifact, BipersistenceModule)> {
    let bytes = read_bounded_artifact(path, limits.max_bytes, "bipersistence artifact")?;
    BipersistenceArtifact::decode_with_module(&bytes, limits)
}

pub(super) fn record_ranks(
    artifact: &mut BipersistenceArtifact,
    module: &BipersistenceModule,
    cli: &BipersistenceCli,
    limits: BipersistenceArtifactLimits,
) -> Result<()> {
    for values in cli.rectangles.chunks_exact(4) {
        artifact.record_rectangle(
            module,
            BipersistenceRectangle::new(
                Bigrade::new(values[0], values[1]),
                Bigrade::new(values[2], values[3]),
            )?,
            limits,
        )?;
    }
    for path in &cli.regions {
        artifact.record_region(module, read_region(path, limits.max_bytes)?, limits)?;
    }
    Ok(())
}

fn selected_classes(
    module: &BipersistenceModule,
    cli: &BipersistenceCli,
) -> Result<Vec<(Bigrade, Vec<BipersistenceTerm>)>> {
    let mut selections = basis_selections(&cli.classes);
    selections.extend(cocycle_selections(module, cli)?);
    selections.sort();
    selections.dedup();
    if cli.circular && selections.is_empty() {
        return Err(Error::InvalidInput(
            "--circular requires at least one --class or --class-cocycle".into(),
        ));
    }
    Ok(selections)
}

pub(super) fn record_class_claims(
    artifact: &mut BipersistenceArtifact,
    module: &BipersistenceModule,
    cli: &BipersistenceCli,
    limits: BipersistenceArtifactLimits,
) -> Result<()> {
    let selections = selected_classes(module, cli)?;
    let circular_params = CircularCoordinateParams::default()
        .with_tolerance(cli.tolerance)
        .with_max_iterations(cli.max_iterations);
    for (grade, class) in selections {
        let atlas = module.class_atlas(grade, &class)?;
        artifact.record_class_atlas(module, &atlas, limits)?;
        if cli.circular {
            artifact.record_circular_family(module, &atlas, circular_params, limits)?;
        }
    }
    Ok(())
}

fn read_region(path: &Path, maximum_bytes: usize) -> Result<BipersistenceRegion> {
    let bytes = read_bounded_artifact(path, maximum_bytes, "bipersistence region")?;
    let text = std::str::from_utf8(&bytes)
        .map_err(|error| Error::InvalidInput(format!("invalid region file: {error}")))?;
    let mut grades = Vec::new();
    for (line_index, line) in text.lines().enumerate() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let fields = line.split_whitespace().collect::<Vec<_>>();
        if fields.len() != 2 {
            return Err(Error::InvalidInput(format!(
                "region line {} needs scale and density indices",
                line_index + 1
            )));
        }
        grades.push(Bigrade::new(
            parse_grid_index(fields[0], "region scale index")?,
            parse_grid_index(fields[1], "region density index")?,
        ));
    }
    BipersistenceRegion::new(grades)
}

fn basis_selections(values: &[usize]) -> Vec<(Bigrade, Vec<BipersistenceTerm>)> {
    values
        .chunks_exact(3)
        .map(|values| {
            (
                Bigrade::new(values[0], values[1]),
                vec![BipersistenceTerm {
                    basis_index: values[2],
                    coefficient: 1,
                }],
            )
        })
        .collect()
}

fn cocycle_selections(
    module: &BipersistenceModule,
    cli: &BipersistenceCli,
) -> Result<Vec<(Bigrade, Vec<BipersistenceTerm>)>> {
    let modulus = module.modulus();
    cli.class_cocycles
        .chunks_exact(3)
        .map(|values| {
            let scale = parse_grid_index(&values[0], "class cocycle scale index")?;
            let density = parse_grid_index(&values[1], "class cocycle density index")?;
            let grade = Bigrade::new(scale, density);
            let rows =
                read_circular_cocycle(Path::new(&values[2]), modulus, cli.max_artifact_bytes)?;
            let terms = crate::circular::oriented_ripser_terms(
                module.h1_graph(grade)?,
                modulus,
                0.0,
                &rows,
            )?;
            let cochain = terms
                .into_iter()
                .map(|term| CochainTerm {
                    simplex: vec![term.u, term.v],
                    coefficient: term.coefficient,
                })
                .collect::<Vec<_>>();
            let coordinates = module
                .cohomology_space(grade)?
                .coordinates_of_cocycle(&cochain)?;
            if coordinates.is_empty() {
                return Err(Error::InvalidInput(
                    "a selected degree-Rips cocycle is cohomologically zero".into(),
                ));
            }
            Ok((
                grade,
                coordinates
                    .into_iter()
                    .map(|(basis_index, coefficient)| BipersistenceTerm {
                        basis_index,
                        coefficient,
                    })
                    .collect(),
            ))
        })
        .collect()
}

fn parse_grid_index(value: &str, name: &str) -> Result<usize> {
    value
        .parse()
        .map_err(|error| Error::InvalidInput(format!("invalid {name} {value:?}: {error}")))
}
