//! Fixed-scale cohomology and circular-coordinate workflows.

use std::fmt::Write as _;
use std::path::Path;

use crate::{
    CircularCoordinate, CircularCoordinateArtifact, CircularCoordinateParams, CochainTerm, Cocycle,
    CohomologyLimits, PersistentClass, SparseDistanceMatrix, circular_coordinate,
    circular_coordinate_for_class, circular_coordinate_with_integral_lift,
    cocycle_from_ripser_terms, cohomology_relation, cohomology_space,
};

use super::args::{CircularCli, CohomologyCli};
use super::circular_input::read_integral_lift;
use super::class_record::read_persistent_class;
use super::input::{encode_phase_bytes, invalid_input, read_circular_cocycle, read_proof_input};
use super::output::{OutputSet, validate_output_paths, write_via_temporary};

pub(super) fn run_cohomology(cli: CohomologyCli) -> crate::Result<()> {
    validate_cocycle_export(&cli)?;
    let limits = CohomologyLimits::default();
    cli.source.validate(limits.max_vertices)?;
    let graph = read_proof_input(
        &cli.input,
        cli.source,
        cli.threads,
        Some(cli.scale),
        limits.max_vertices,
    )?;
    let space = cohomology_space(&graph, cli.dimension, cli.scale, cli.modulus, limits)?;
    report_cohomology_space(&space);
    if let Some(other) = &cli.other {
        let other_graph = read_proof_input(
            other,
            cli.source,
            cli.threads,
            Some(cli.scale),
            limits.max_vertices,
        )?;
        let other_space =
            cohomology_space(&other_graph, cli.dimension, cli.scale, cli.modulus, limits)?;
        let relation = cohomology_relation(&graph, &space, &other_graph, &other_space, limits)?;
        println!(
            "relation rank {} from image ranks {} and {}, kernel ranks {} and {}; isomorphism {}",
            relation.relation_rank(),
            relation.old_image_rank(),
            relation.new_image_rank(),
            relation.old_kernel_rank(),
            relation.new_kernel_rank(),
            relation.is_isomorphism()
        );
    }
    write_selected_cocycle(&cli, space.basis())
}

fn report_cohomology_space(space: &crate::CohomologySpace) {
    println!(
        "H{} at {} over Z/{} has rank {} and space id {}",
        space.dimension(),
        space.scale(),
        space.modulus(),
        space.rank(),
        space.id()
    );
    for class in space.basis() {
        let mut terms = String::new();
        for (position, term) in class.terms.iter().enumerate() {
            if position != 0 {
                terms.push_str(", ");
            }
            write!(terms, "{:?}:{}", term.simplex, term.coefficient)
                .expect("writing to a string cannot fail");
        }
        println!("basis {} {} [{}]", class.basis_index, class.id, terms);
    }
}

fn validate_cocycle_export(cli: &CohomologyCli) -> crate::Result<()> {
    match (cli.cocycle.as_deref(), cli.basis) {
        (None, None) => Ok(()),
        (Some(output), Some(_)) => {
            if cli.dimension != 1 {
                return Err(invalid_input("--cocycle requires --homology-dim 1"));
            }
            validate_output_paths(
                "cohomology",
                std::iter::once(cli.input.as_path()).chain(cli.other.as_deref()),
                &[("cocycle", Some(output))],
            )
        }
        _ => Err(invalid_input("--cocycle and --basis must be used together")),
    }
}

fn write_selected_cocycle(
    cli: &CohomologyCli,
    basis: &[crate::CohomologyClass],
) -> crate::Result<()> {
    let (Some(path), Some(index)) = (cli.cocycle.as_deref(), cli.basis) else {
        return Ok(());
    };
    let class = basis.get(index).ok_or_else(|| {
        invalid_input(format!(
            "--basis {index} is out of range for H1 at scale {} over Z/{} (rank {})",
            cli.scale,
            cli.modulus,
            basis.len()
        ))
    })?;
    write_ripser_cocycle(path, &class.terms, cli.modulus)
}

fn write_ripser_cocycle(path: &Path, terms: &[CochainTerm], modulus: u32) -> crate::Result<()> {
    let mut output = String::new();
    for term in terms {
        let [u, v] = term.simplex.as_slice() else {
            return Err(invalid_input(
                "selected H1 basis contains a non-edge simplex",
            ));
        };
        writeln!(output, "{v} {u} {}", modulus - term.coefficient)
            .expect("writing to a string cannot fail");
    }
    write_via_temporary(path, output.as_bytes())
}

pub(super) fn run_circular(cli: CircularCli) -> crate::Result<()> {
    validate_output_paths(
        "circular",
        [cli.input.as_path(), cli.cocycle.as_path()]
            .into_iter()
            .chain(cli.other.as_deref())
            .chain(cli.integral_lift.as_deref()),
        &[
            ("artifact", Some(cli.output.as_path())),
            ("phase", cli.phases.as_deref()),
            ("continued phase", cli.continued_phases.as_deref()),
        ],
    )?;
    let params = CircularCoordinateParams {
        tolerance: cli.tolerance,
        max_iterations: cli.max_iterations,
        cohomology: CohomologyLimits::default(),
    };
    cli.source.validate(params.cohomology.max_vertices)?;
    let selected = selected_class(&cli)?;
    let scale = circular_scale(selected.as_ref(), cli.scale)?;
    validate_circular_continuation(&cli, selected.as_ref())?;
    let (graph, coordinate) = prepare_circular_input(&cli, selected.as_ref(), params, scale)?;
    write_circular_outputs(&cli, &graph, &coordinate, params, scale)
}

fn prepare_circular_input(
    cli: &CircularCli,
    selected: Option<&PersistentClass>,
    params: CircularCoordinateParams,
    scale: f64,
) -> crate::Result<(SparseDistanceMatrix, CircularCoordinate)> {
    let graph = read_proof_input(
        &cli.input,
        cli.source,
        cli.threads,
        Some(scale),
        params.cohomology.max_vertices,
    )?;
    let coordinate = circular_coordinate_input(cli, selected, &graph, params, scale)?;
    Ok((graph, coordinate))
}

fn write_circular_outputs(
    cli: &CircularCli,
    graph: &SparseDistanceMatrix,
    coordinate: &CircularCoordinate,
    params: CircularCoordinateParams,
    scale: f64,
) -> crate::Result<()> {
    let (artifact, continued_phases) = circular_artifact(cli, graph, coordinate, params, scale)?;
    let bytes = artifact.encode().map_err(invalid_input)?;
    let mut outputs = OutputSet::default();
    outputs.stage(&cli.output, &bytes)?;
    stage_phases(&mut outputs, cli.phases.as_deref(), &coordinate.phase)?;
    if let Some(phases) = continued_phases {
        stage_phases(&mut outputs, cli.continued_phases.as_deref(), &phases)?;
    }
    outputs.publish()?;
    println!(
        "wrote {} circular states, {} coordinates, and {} active edges to {}",
        artifact.summary().states,
        artifact.summary().coordinates,
        artifact.summary().edges,
        cli.output.display()
    );
    Ok(())
}

fn stage_phases(outputs: &mut OutputSet, path: Option<&Path>, phases: &[f64]) -> crate::Result<()> {
    if let Some(path) = path {
        outputs.stage(path, &encode_phase_bytes(phases, usize::MAX)?)?;
    }
    Ok(())
}

fn circular_scale(selected: Option<&PersistentClass>, declared: Option<f64>) -> crate::Result<f64> {
    selected
        .map(|class| class.cocycle.scale)
        .or(declared)
        .ok_or_else(|| crate::Error::InvalidInput("raw circular cocycle rows require --at".into()))
}

fn validate_circular_continuation(
    cli: &CircularCli,
    selected: Option<&PersistentClass>,
) -> crate::Result<()> {
    if cli.integral_lift.is_none() || cli.other.is_none() {
        return Ok(());
    }
    let modulus = selected
        .map(|class| class.cocycle.modulus)
        .or(cli.modulus)
        .unwrap_or(47);
    if modulus == 2 {
        return Err(crate::Error::InvalidInput(
            "modulus 2 supplied lifts cannot be used with --continue-to; continuation computes the new coordinate automatically".into(),
        ));
    }
    Ok(())
}

fn circular_coordinate_input(
    cli: &CircularCli,
    selected: Option<&PersistentClass>,
    graph: &SparseDistanceMatrix,
    params: CircularCoordinateParams,
    scale: f64,
) -> crate::Result<CircularCoordinate> {
    if let Some(path) = &cli.integral_lift {
        let cocycle = circular_cocycle_input(cli, selected, graph, scale)?;
        let integral = read_integral_lift(path, cli.max_record_bytes, graph.len())?;
        return circular_coordinate_with_integral_lift(graph, &cocycle, &integral, params);
    }
    if let Some(class) = selected {
        validate_selected_class(cli, class, scale)?;
        circular_coordinate_for_class(graph, class, params)
    } else {
        raw_circular_coordinate(cli, graph, params, scale)
    }
}

fn circular_cocycle_input(
    cli: &CircularCli,
    selected: Option<&PersistentClass>,
    graph: &SparseDistanceMatrix,
    scale: f64,
) -> crate::Result<Cocycle> {
    if let Some(class) = selected {
        validate_selected_class(cli, class, scale)?;
        class.validate_provenance(graph)?;
        return Ok(class.cocycle.clone());
    }
    raw_circular_cocycle(cli, graph, scale)
}

fn validate_selected_class(
    cli: &CircularCli,
    class: &PersistentClass,
    scale: f64,
) -> crate::Result<()> {
    if cli.scale.is_some_and(|declared| declared != scale) {
        return Err(crate::Error::InvalidInput(
            "--at differs from the selected persistent class scale".into(),
        ));
    }
    if cli
        .modulus
        .is_some_and(|declared| declared != class.cocycle.modulus)
    {
        return Err(crate::Error::InvalidInput(
            "--modulus differs from the selected persistent class field".into(),
        ));
    }
    Ok(())
}

fn raw_circular_cocycle(
    cli: &CircularCli,
    graph: &SparseDistanceMatrix,
    scale: f64,
) -> crate::Result<Cocycle> {
    let modulus = cli.modulus.unwrap_or(47);
    let rows = read_circular_cocycle(&cli.cocycle, modulus, cli.max_record_bytes)?;
    cocycle_from_ripser_terms(graph, modulus, scale, &rows)
}

fn raw_circular_coordinate(
    cli: &CircularCli,
    graph: &SparseDistanceMatrix,
    params: CircularCoordinateParams,
    scale: f64,
) -> crate::Result<CircularCoordinate> {
    let cocycle = raw_circular_cocycle(cli, graph, scale)?;
    circular_coordinate(graph, &cocycle, params)
}

fn selected_class(cli: &CircularCli) -> crate::Result<Option<PersistentClass>> {
    let Some(selection) = &cli.class else {
        return Ok(None);
    };
    let [space, basis] = selection.as_slice() else {
        return Err(crate::Error::InvalidInput(
            "--class needs one class-space position and one basis position".into(),
        ));
    };
    read_persistent_class(&cli.cocycle, *space, *basis, cli.max_record_bytes).map(Some)
}

fn circular_artifact(
    cli: &CircularCli,
    graph: &SparseDistanceMatrix,
    coordinate: &CircularCoordinate,
    params: CircularCoordinateParams,
    scale: f64,
) -> crate::Result<(CircularCoordinateArtifact, Option<Vec<f64>>)> {
    let Some(other_path) = &cli.other else {
        return Ok((
            CircularCoordinateArtifact::from_coordinate(graph, coordinate)?,
            None,
        ));
    };
    let other = read_proof_input(
        other_path,
        cli.source,
        cli.threads,
        Some(scale),
        params.cohomology.max_vertices,
    )?;
    let (artifact, continuation) =
        CircularCoordinateArtifact::build_continuation(graph, coordinate, &other, params)?;
    eprintln!(
        "circular continuation: {:?}, ambiguity rank {}",
        continuation.topology.kind,
        continuation.topology.ambiguity.len()
    );
    Ok((artifact, continued_phases(cli, continuation)?))
}

fn continued_phases(
    cli: &CircularCli,
    continuation: crate::CircularCoordinateContinuation,
) -> crate::Result<Option<Vec<f64>>> {
    if cli.continued_phases.is_none() {
        return Ok(None);
    }
    let continued = continuation.coordinate.ok_or_else(|| {
        crate::Error::InvalidInput(format!(
            "continued phases need a unique continuation, got {:?}",
            continuation.topology.kind
        ))
    })?;
    Ok(Some(continued.phase))
}
