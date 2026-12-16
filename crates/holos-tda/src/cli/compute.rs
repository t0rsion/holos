//! Main persistence computation and explanation workflows.

use std::io::Write;
use std::path::Path;

use clap::ValueEnum;

use crate::collapse::wire::CollapseArtifact;
use crate::distances::{FlatPoints, LowerTriangle};
use crate::io;
use crate::scalar::points::PointPlan;
use crate::{
    DistanceMatrix, PointCloudGraph, PointCloudParams, RipsParams, SparseDistanceMatrix,
    rips_persistence_with_classes_sparse,
};

use super::args::{Cli, InputFormat};
use super::class_record::stage_representatives;
use super::cycle_record::{stage_cycles, validate_cycle_options};
use super::input::invalid_input;
use super::output::{OutputSet, validate_output_paths};

fn report_collapse(collapsed: &crate::collapse::CollapsedRips) {
    let s = &collapsed.stats;
    eprintln!(
        "collapse: kept {} of {} edges, removed {}, {} passes",
        s.output_edges, s.input_edges, s.removed_edges, s.epochs
    );
    eprintln!(
        "collapse detail: {} edge tests, {} witness segments, \
         max common neighborhood {}",
        s.edge_tests, s.witness_segments, s.max_common_neighborhood
    );
}

fn stage_collapse_artifact(
    outputs: &mut OutputSet,
    collapsed: &crate::collapse::CollapsedRips,
    path: &Path,
) -> crate::Result<usize> {
    let artifact = CollapseArtifact::from_result(collapsed).map_err(invalid_input)?;
    let bytes = artifact.encode().map_err(invalid_input)?;
    outputs.stage(path, &bytes)?;
    Ok(bytes.len())
}

fn report_h1_outputs(cli: &Cli, count: usize) {
    if let Some(path) = &cli.representatives {
        eprintln!(
            "H1 representatives: wrote {count} classes to {}",
            path.display()
        );
    }
    if let Some(path) = &cli.cycles {
        eprintln!("H1 cycles: wrote {count} cycles to {}", path.display());
    }
}

fn report_collapse_verification(format: InputFormat, cli: &Cli) {
    let count = cli
        .source
        .vertex_count
        .map(|n| format!(" --vertex-count {n}"))
        .unwrap_or_default();
    let format = format.to_possible_value().expect("missing format name");
    let threshold = cli
        .threshold
        .map(|value| format!(" --threshold={value}"))
        .unwrap_or_default();
    eprintln!(
        "Verify with `holos verify-collapse --format {}{count}{threshold} -- INPUT ARTIFACT`",
        format.get_name()
    );
}

fn compute_collapsed(
    matrix: &impl crate::distances::Distances,
    params: &RipsParams,
    cli: &Cli,
) -> crate::Result<crate::Diagram> {
    let mut outputs = OutputSet::default();
    let mut certificate = None;
    let report = |collapsed: &crate::collapse::CollapsedRips| {
        report_collapse(collapsed);
        if let Some(path) = &cli.collapse_certificate {
            certificate = Some((
                path,
                stage_collapse_artifact(&mut outputs, collapsed, path)?,
            ));
        }
        Ok(())
    };
    let (diagram, count) = if let Some(path) = &cli.representatives {
        let explained = crate::scalar::collapse_and_explain(matrix, params, report)?;
        stage_representatives(&mut outputs, path, &explained)?;
        let count = explained.class_count();
        (explained.diagram, count)
    } else {
        (
            crate::scalar::collapse_and_solve(matrix, params, report)?,
            0,
        )
    };
    outputs.publish()?;
    if let Some((path, size)) = certificate {
        eprintln!(
            "collapse artifact: wrote {size} bytes to {}",
            path.display()
        );
    }
    report_h1_outputs(cli, count);
    Ok(diagram)
}

pub(super) fn run(cli: Cli) -> crate::Result<()> {
    let format = cli.source.format(&cli.input);
    let params = compute_params(&cli);
    validate_compute_options(&cli)?;
    let (diagram, n_points) = match format {
        InputFormat::Sparse => compute_sparse_input(&cli, &params)?,
        InputFormat::PointCloud => compute_point_input(&cli, &params)?,
        InputFormat::LowerDistance => compute_lower_input(&cli, &params)?,
    };
    write_cli_diagram(
        &diagram,
        cli.output,
        cli.dim.min(n_points.saturating_sub(1)),
    )?;
    if cli.collapse_certificate.is_some() {
        report_collapse_verification(format, &cli);
    }
    Ok(())
}

fn compute_params(cli: &Cli) -> RipsParams {
    RipsParams {
        max_dim: cli.dim,
        // None lets the library apply the input's own default.
        threshold: cli.threshold,
        modulus: cli.modulus,
        threads: cli.threads.max(1),
        use_emergent_pairs: !cli.no_emergent_pairs,
        use_apparent_pairs: !cli.no_apparent_pairs,
        use_clearing: !cli.no_clearing,
        use_adjacency_rows: !cli.no_adjacency_rows,
        collapse_edges: false,
        engine: cli.engine,
        dense_storage: cli.dense_storage,
        factorization: cli.factorization,
    }
}

fn validate_compute_options(cli: &Cli) -> crate::Result<()> {
    cli.source.validate(u32::MAX as usize)?;
    validate_collapse_options(cli)?;
    validate_cycle_options(cli)?;
    validate_explain_options(cli)?;
    validate_output_paths(
        "diagram",
        [cli.input.as_path()],
        &[
            ("collapse certificate", cli.collapse_certificate.as_deref()),
            ("representatives", cli.representatives.as_deref()),
            ("cycles", cli.cycles.as_deref()),
        ],
    )
}

fn validate_collapse_options(cli: &Cli) -> crate::Result<()> {
    if cli.collapse_certificate.is_some() && !cli.collapse_edges {
        return Err(crate::Error::InvalidInput(
            "--collapse-certificate requires --collapse-edges".into(),
        ));
    }
    Ok(())
}

fn validate_explain_options(cli: &Cli) -> crate::Result<()> {
    if cli.representatives.is_some() && cli.dim < 1 {
        return Err(crate::Error::InvalidInput(
            "--representatives requires --dim of at least 1".into(),
        ));
    }
    Ok(())
}

fn compute_sparse_input(cli: &Cli, params: &RipsParams) -> crate::Result<(crate::Diagram, usize)> {
    let matrix = cli
        .source
        .read_sparse(&cli.input, params.threads, u32::MAX as usize)?;
    report_sparse_input(&matrix, cli.threshold);
    let diagram = compute_sparse_matrix(&matrix, params, cli)?;
    Ok((diagram, matrix.len()))
}

fn report_sparse_input(matrix: &SparseDistanceMatrix, threshold: Option<f64>) {
    match threshold {
        Some(value) => eprintln!(
            "{} points, {} edges, threshold {value}",
            matrix.len(),
            matrix.num_edges()
        ),
        None => eprintln!(
            "{} points, {} edges, no threshold (all listed edges)",
            matrix.len(),
            matrix.num_edges()
        ),
    }
}

fn compute_sparse_matrix(
    matrix: &SparseDistanceMatrix,
    params: &RipsParams,
    cli: &Cli,
) -> crate::Result<crate::Diagram> {
    if cli.collapse_edges {
        return compute_collapsed(matrix, params, cli);
    }
    if let Some(path) = &cli.cycles {
        return compute_cycles(matrix, params, cli, path);
    }
    if let Some(path) = &cli.representatives {
        let mut outputs = OutputSet::default();
        let explained = rips_persistence_with_classes_sparse(matrix, params)?;
        stage_representatives(&mut outputs, path, &explained)?;
        outputs.publish()?;
        report_h1_outputs(cli, explained.class_count());
        return Ok(explained.diagram);
    }
    crate::rips_persistence_sparse(matrix, params)
}

fn compute_cycles(
    matrix: &SparseDistanceMatrix,
    params: &RipsParams,
    cli: &Cli,
    path: &Path,
) -> crate::Result<crate::Diagram> {
    let mut outputs = OutputSet::default();
    let result = if let Some(representatives) = &cli.representatives {
        let (explained, cycles) = crate::rips_cycles_with_classes_sparse(matrix, params)?;
        stage_representatives(&mut outputs, representatives, &explained)?;
        crate::CycleDiagram {
            diagram: explained.diagram,
            cycles,
        }
    } else {
        crate::rips_cycles_sparse(matrix, params)?
    };
    stage_cycles(&mut outputs, path, params.modulus, &result)?;
    outputs.publish()?;
    report_h1_outputs(cli, result.cycles.len());
    Ok(result.diagram)
}

fn compute_point_input(cli: &Cli, params: &RipsParams) -> crate::Result<(crate::Diagram, usize)> {
    let cloud = io::read_flat_point_cloud(&cli.input, params.threads)?;
    let diagram = solve_cloud(&cloud, cli, params)?;
    Ok((diagram, cloud.len()))
}

fn point_graph_params(
    cloud: &FlatPoints<'_>,
    params: &RipsParams,
) -> crate::Result<Option<PointCloudParams>> {
    let Some(threshold) = params.threshold else {
        return Ok(None);
    };
    crate::distances::validate_graph_params(cloud.len(), threshold)?;
    let graph = PointCloudParams::new(threshold).with_threads(params.threads);
    Ok(Some(graph.with_strategy(
        graph.resolved_strategy(cloud.dimensions()),
    )))
}

fn diagram_only(cli: &Cli) -> bool {
    !cli.collapse_edges && cli.cycles.is_none() && cli.representatives.is_none()
}

fn solve_cloud(
    cloud: &FlatPoints<'_>,
    cli: &Cli,
    params: &RipsParams,
) -> crate::Result<crate::Diagram> {
    let graph = point_graph_params(cloud, params)?;
    if diagram_only(cli) {
        if let Some(plan) = PointPlan::select(cloud, params, graph.map(|g| g.strategy)) {
            return solve_direct(cloud.len(), plan, params, graph);
        }
        if let Some(result) = crate::scalar::prefix::try_cloud_prefix(cloud, params).transpose() {
            let radius = crate::distances::point_radius(cloud.data(), cloud.dimensions());
            eprintln!(
                "{} points, threshold {radius} (enclosing radius)",
                cloud.len()
            );
            return result;
        }
    }
    if let Some(graph) = graph {
        let built = PointCloudGraph::from_cloud(cloud, graph)?;
        report_graph(cloud.len(), built.stats().edges, graph);
        compute_sparse_matrix(built.matrix(), params, cli)
    } else {
        let dist = DistanceMatrix::from_cloud(cloud, params.threads)?;
        compute_dense_matrix(&dist, params, cli)
    }
}

fn solve_direct(
    n: usize,
    plan: PointPlan<'_>,
    params: &RipsParams,
    graph: Option<PointCloudParams>,
) -> crate::Result<crate::Diagram> {
    let checked = crate::solver::validate_params(params)
        .and_then(|_| crate::solver::check_indices(n, params));
    if let Some(graph) = graph {
        let mut edges = 0;
        let diagram = plan.solve(graph.threshold, Some(&mut edges));
        report_graph(n, edges, graph);
        checked?;
        return Ok(diagram);
    }
    if params.max_dim != 0 || checked.is_ok() {
        eprintln!("{n} points, threshold {} (enclosing radius)", plan.radius());
    }
    checked?;
    Ok(plan.solve(f64::INFINITY, None))
}

fn report_graph(n: usize, edges: usize, graph: PointCloudParams) {
    eprintln!(
        "{n} points, {edges} edges, threshold {}, {:?} point construction",
        graph.threshold, graph.strategy
    );
}

fn compute_lower_input(cli: &Cli, params: &RipsParams) -> crate::Result<(crate::Diagram, usize)> {
    if diagram_only(cli)
        && params.engine == crate::Engine::Auto
        && crate::scalar::h0::compact(params)
    {
        return compute_lower_h0(cli, params);
    }
    let cutoff = params
        .threshold
        .filter(|_| !cli.collapse_edges && params.engine != crate::Engine::Dense);
    match io::read_lower(&cli.input, params.threads, cutoff)? {
        io::LowerInput::Full(matrix) => {
            let diagram = compute_dense_matrix(&matrix, params, cli)?;
            Ok((diagram, matrix.len()))
        }
        io::LowerInput::Packed(matrix) => compute_packed(matrix, params, cli),
    }
}

fn compute_packed(
    matrix: crate::distances::clipped::Clipped,
    params: &RipsParams,
    cli: &Cli,
) -> crate::Result<(crate::Diagram, usize)> {
    let n = matrix.len();
    report_threshold(n, matrix.cutoff(), false);
    let diagram = if diagram_only(cli) {
        crate::scalar::solve_clipped(matrix, params)?
    } else {
        compute_sparse_matrix(&matrix.into_graph()?, params, cli)?
    };
    Ok((diagram, n))
}

fn compute_lower_h0(cli: &Cli, params: &RipsParams) -> crate::Result<(crate::Diagram, usize)> {
    let mut forest = crate::scalar::h0::lower::Forest::new(params.threshold);
    let n = io::read_lower_rows(&cli.input, params.threads, |row| forest.add(row))?;
    let threshold = forest.threshold();
    report_threshold(n, threshold, params.threshold.is_none());
    crate::scalar::h0::validate(n, params)?;
    Ok((forest.diagram(threshold), n))
}

fn report_threshold(n: usize, threshold: f64, enclosing: bool) {
    let suffix = if enclosing { " (enclosing radius)" } else { "" };
    eprintln!("{n} points, threshold {threshold}{suffix}");
}

fn compute_dense_matrix(
    matrix: &DistanceMatrix,
    params: &RipsParams,
    cli: &Cli,
) -> crate::Result<crate::Diagram> {
    let threshold = cli.threshold.unwrap_or_else(|| matrix.enclosing_radius());
    report_threshold(matrix.len(), threshold, cli.threshold.is_none());
    if cli.collapse_edges {
        return compute_collapsed(matrix, params, cli);
    }
    let mut resolved = params.clone();
    resolved.threshold = Some(threshold);
    if cli.cycles.is_some() || cli.representatives.is_some() {
        let sparse = matrix.to_sparse_at(threshold)?;
        return compute_sparse_matrix(&sparse, &resolved, cli);
    }
    crate::rips_persistence(matrix, &resolved)
}

pub(super) fn write_cli_diagram(
    diagram: &crate::Diagram,
    format: io::OutputFormat,
    max_dim: usize,
) -> crate::Result<()> {
    let stdout = std::io::stdout();
    let mut out = std::io::BufWriter::with_capacity(1 << 16, stdout.lock());
    io::write_diagram(&mut out, diagram, format, max_dim)?;
    out.flush()
        .map_err(|error| crate::Error::Io(error.to_string()))
}
