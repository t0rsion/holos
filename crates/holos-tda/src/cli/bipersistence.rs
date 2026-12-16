use std::fmt::Write as _;
use std::path::{Path, PathBuf};

use clap::Args;

use super::output::OutputSet;
use super::{GraphInput, read_proof_input};
use crate::{
    Bigrade, BipersistenceArtifact, BipersistenceArtifactLimits, BipersistenceLimits,
    BipersistenceModule, BipersistenceRectangleClaim, BipersistenceRegionClaim, BipersistenceTerm,
    CircularCoordinateFamily, CircularCoordinateFamilyStatus, ClassExtensionKind,
    CohomologyClassAtlas, DegreeRipsBifiltration, DegreeRipsParams, Error, Result,
};

mod input;

#[derive(Args)]
#[command(
    about = "Build or reopen a checked degree-Rips H1 module",
    after_help = "By default, the grid pairs every critical scale with every minimum degree.
The module stores one node per pair. To select a single node, use both axes,
for example --scale 1 --minimum-degree 0.

Use holos bipersistence INPUT --preflight to inspect the grid. If the grid
exceeds a node or cover limit, the command prints the JSON before it fails.
Preflight still reads the graph and can compute all pairwise distances for
point clouds. The counts do not estimate memory or running time.

Grid coordinates are zero-based indices into the scales and minimum_degrees
arrays in --preflight and --report. A class cocycle contains `u v coefficient`
rows. Check OUTPUT with holos-check OUTPUT.

To add a claim to a saved grid, use a different output path.
  holos bipersistence --reopen grid.hbp new.hbp --region grades.txt --report new.json

The new artifact and report include the stored claims. Verification uses
each saved family's solver settings. With --circular, holos replaces a
family only if its base grade and class both match."
)]
pub(super) struct BipersistenceCli {
    /// Point cloud, lower-distance matrix, sparse weighted graph, or `HOLOSBP` artifact with --reopen
    input: PathBuf,

    /// Output `HOLOSBP` artifact. Omit with --preflight
    #[arg(required_unless_present = "preflight")]
    output: Option<PathBuf>,

    /// Verify INPUT and use its graph, axes, and modulus for new claims
    #[arg(
        long,
        conflicts_with_all = [
            "preflight", "format", "vertex_count", "threshold", "scales",
            "minimum_degrees", "modulus", "threads"
        ]
    )]
    reopen: bool,

    /// Print the axes, grid size, and limits as JSON without building the complex or H1 module
    #[arg(
        long,
        conflicts_with_all = [
            "output", "report", "rectangles", "regions", "classes", "class_cocycles",
            "circular", "tolerance", "max_iterations", "max_artifact_bytes"
        ]
    )]
    preflight: bool,

    #[command(flatten)]
    source: GraphInput,

    /// Largest degree-Rips scale. The input default is used when omitted
    #[arg(long, value_name = "T")]
    threshold: Option<f64>,

    /// Repeat in strictly increasing order. If set, --threshold must equal the last scale
    #[arg(long = "scale", value_name = "T")]
    scales: Vec<f64>,

    /// Repeat in strictly decreasing order and end at zero
    #[arg(long = "minimum-degree", value_name = "K")]
    minimum_degrees: Vec<usize>,

    /// Prime coefficient modulus below 32768
    #[arg(long, value_name = "P", default_value_t = 47)]
    modulus: u32,

    /// Rectangle corners as `LOW_SCALE LOW_DENSITY HIGH_SCALE HIGH_DENSITY`
    #[arg(long = "rectangle", value_names = ["S0", "D0", "S1", "D1"], num_args = 4)]
    rectangles: Vec<usize>,

    /// File with `SCALE DENSITY` rows for one connected region. Repeat as needed
    #[arg(long = "region", value_name = "FILE")]
    regions: Vec<PathBuf>,

    /// Canonical basis class as `SCALE DENSITY BASIS`. Repeat as needed
    #[arg(long = "class", value_names = ["S", "D", "B"], num_args = 3)]
    classes: Vec<usize>,

    /// Cocycle class as `SCALE DENSITY FILE`. Scalar multiples select distinct classes
    #[arg(long = "class-cocycle", value_names = ["S", "D", "FILE"], num_args = 3)]
    class_cocycles: Vec<String>,

    /// Add a checked circular coordinate at every unique class extension
    #[arg(long)]
    circular: bool,

    /// Largest relative normal-equation residual for a new circular family
    #[arg(long, value_name = "R", default_value_t = 1e-10)]
    tolerance: f64,

    /// Harmonic solver iteration limit for a new circular family
    #[arg(long, value_name = "N", default_value_t = 10_000)]
    max_iterations: usize,

    /// Write JSON with the axes for claim indices, ranks, fibers, family statuses, and optional phases
    #[arg(long, value_name = "FILE")]
    report: Option<PathBuf>,

    /// Worker budget for input parsing
    #[arg(long, value_name = "N", default_value_t = 1)]
    threads: usize,

    /// Largest grid node count. The cover map limit still applies
    #[arg(long, value_name = "N", default_value_t = BipersistenceLimits::default().max_nodes)]
    max_nodes: usize,

    /// Byte limit for each artifact, region file, and cocycle file
    #[arg(long, value_name = "BYTES", default_value_t = 1usize << 30)]
    max_artifact_bytes: usize,
}

pub(super) fn run(cli: BipersistenceCli) -> Result<()> {
    let limits = input::validate_options(&cli)?;
    if let (true, Some(output)) = (cli.reopen, cli.output.as_deref()) {
        let pair = input::reopen(&cli.input, limits)?;
        return record_claims(output, pair, &cli, limits);
    }
    run_graph(&cli, limits)
}

fn run_graph(cli: &BipersistenceCli, limits: BipersistenceArtifactLimits) -> Result<()> {
    let params = DegreeRipsParams {
        threshold: cli.threshold.or(cli.scales.last().copied()),
        limits: limits.bifiltration,
        ..DegreeRipsParams::default()
    };
    let graph = read_proof_input(
        &cli.input,
        cli.source,
        cli.threads,
        params.threshold,
        params.limits.complex.max_vertices,
    )?;
    let grid = match (cli.scales.is_empty(), cli.minimum_degrees.is_empty()) {
        (true, true) => DegreeRipsBifiltration::critical_grid(&graph, params),
        (false, false) => DegreeRipsBifiltration::declared_grid(
            &graph,
            cli.scales.clone(),
            cli.minimum_degrees.clone(),
            params,
        ),
        _ => Err(Error::InvalidInput(
            "a declared grid needs both --scale and --minimum-degree values".into(),
        )),
    }?;
    let (scales, minimum_degrees) = grid.axes();
    check_grid(cli, scales, minimum_degrees, limits.module)?;
    let Some(output) = cli.output.as_deref() else {
        return Ok(());
    };
    let degree_rips = DegreeRipsBifiltration::from_grid(grid)?;
    let pair = BipersistenceArtifact::build(&degree_rips, cli.modulus, limits)?;
    record_claims(output, pair, cli, limits)
}

fn check_grid(
    cli: &BipersistenceCli,
    scales: impl ExactSizeIterator<Item = f64>,
    minimum_degrees: &[usize],
    limits: BipersistenceLimits,
) -> Result<()> {
    let (nodes, covers) = BipersistenceModule::grid_sizes(scales.len(), minimum_degrees.len())?;
    if cli.preflight {
        let grid = if cli.scales.is_empty() {
            "critical"
        } else {
            "declared"
        };
        let mut json = format!(
            "{{\n  \"grid\": \"{grid}\",\n  \"modulus\": {},\n  \
             \"scale_count\": {},\n  \"density_count\": {},\n  \
             \"nodes\": {nodes},\n  \"max_nodes\": {},\n  \
             \"cover_maps\": {covers},\n  \"max_cover_maps\": {}",
            cli.modulus,
            scales.len(),
            minimum_degrees.len(),
            limits.max_nodes,
            limits.max_cover_maps,
        );
        write_axes(&mut json, scales, minimum_degrees);
        println!("{json}\n}}");
    }
    if let Err(error) = limits.check_grid(nodes, covers) {
        eprintln!(
            "The grid has {nodes} nodes and {covers} cover maps. \
             Use --scale and --minimum-degree to choose a smaller grid."
        );
        return Err(error);
    }
    Ok(())
}

fn record_claims(
    output: &Path,
    (mut artifact, module): (BipersistenceArtifact, BipersistenceModule),
    cli: &BipersistenceCli,
    limits: BipersistenceArtifactLimits,
) -> Result<()> {
    input::record_ranks(&mut artifact, &module, cli, limits)?;
    input::record_class_claims(&mut artifact, &module, cli, limits)?;
    drop(module);
    let mut families = Vec::new();
    let collect = cli.report.is_some().then_some(&mut families);
    let artifact_bytes = artifact.encode_with_families(limits, collect)?;
    let mut outputs = OutputSet::default();
    outputs.stage(output, &artifact_bytes)?;
    if let Some(path) = &cli.report {
        outputs.stage(path, report_json(&artifact, &families).as_bytes())?;
    }
    outputs.publish()?;
    let summary = artifact.summary();
    println!(
        "wrote degree-Rips H1 module with {} nodes, {} cover maps, {} rectangle claims, {} connected-region claims, {} class atlases, and {} circular families to {}",
        summary.nodes,
        summary.cover_maps,
        summary.rectangles,
        summary.regions,
        summary.class_atlases,
        summary.circular_families,
        output.display(),
    );
    Ok(())
}

fn report_json(artifact: &BipersistenceArtifact, families: &[CircularCoordinateFamily]) -> String {
    let mut json = String::new();
    write_report_header(&mut json, artifact);
    write_report_nodes(&mut json, artifact);
    write_report_rectangles(&mut json, artifact.rectangles());
    write_report_regions(&mut json, artifact.regions());
    write_report_atlases(&mut json, artifact.class_atlases());
    write_report_families(&mut json, families);
    json
}

fn write_report_header(json: &mut String, artifact: &BipersistenceArtifact) {
    json.push_str("{\n  \"format\": \"holos-degree-rips-report-v1\",\n  \"modulus\": ");
    write!(json, "{}", artifact.modulus()).expect("writing to a string cannot fail");
    write_axes(json, artifact.scales(), artifact.minimum_degrees());
    json.push_str(",\n  \"nodes\": [");
}

fn write_axes(json: &mut String, scales: impl Iterator<Item = f64>, minimum_degrees: &[usize]) {
    json.push_str(",\n  \"scales\": [");
    for (position, scale) in scales.enumerate() {
        if position != 0 {
            json.push(',');
        }
        write!(json, "{scale}").expect("writing to a string cannot fail");
    }
    json.push_str("],\n  \"minimum_degrees\": [");
    for (position, degree) in minimum_degrees.iter().enumerate() {
        if position != 0 {
            json.push(',');
        }
        write!(json, "{degree}").expect("writing to a string cannot fail");
    }
    json.push(']');
}

fn write_report_nodes(json: &mut String, artifact: &BipersistenceArtifact) {
    for (position, node) in artifact.nodes().iter().enumerate() {
        if position != 0 {
            json.push(',');
        }
        write!(
            json,
            "\n    {{\"scale_index\":{},\"density_index\":{},\"rank\":{}}}",
            node.grade.scale(),
            node.grade.density(),
            node.rank,
        )
        .expect("writing to a string cannot fail");
    }
    json.push_str("\n  ],\n  \"rectangles\": [");
}

fn write_report_rectangles(json: &mut String, rectangles: &[BipersistenceRectangleClaim]) {
    for (position, claim) in rectangles.iter().enumerate() {
        if position != 0 {
            json.push(',');
        }
        let low = claim.rectangle.lower;
        let high = claim.rectangle.upper;
        write!(
            json,
            "\n    {{\"low\":[{},{}],\"high\":[{},{}],\"rank\":{}}}",
            low.scale(),
            low.density(),
            high.scale(),
            high.density(),
            claim.rank,
        )
        .expect("writing to a string cannot fail");
    }
    json.push_str("\n  ],\n  \"regions\": [");
}

fn write_report_regions(json: &mut String, regions: &[BipersistenceRegionClaim]) {
    for (position, claim) in regions.iter().enumerate() {
        if position != 0 {
            json.push(',');
        }
        json.push_str("\n    {\"grades\":[");
        for (grade_position, grade) in claim.region.grades().iter().enumerate() {
            if grade_position != 0 {
                json.push(',');
            }
            write!(json, "[{},{}]", grade.scale(), grade.density())
                .expect("writing to a string cannot fail");
        }
        write!(json, "],\"rank\":{}}}", claim.rank).expect("writing to a string cannot fail");
    }
    json.push_str("\n  ],\n  \"class_atlases\": [");
}

fn write_report_atlases(json: &mut String, atlases: &[CohomologyClassAtlas]) {
    for (position, atlas) in atlases.iter().enumerate() {
        if position != 0 {
            json.push(',');
        }
        write_atlas_json(json, atlas);
    }
    json.push_str("\n  ],\n  \"circular_families\": [");
}

fn write_report_families(json: &mut String, families: &[CircularCoordinateFamily]) {
    for (position, family) in families.iter().enumerate() {
        if position != 0 {
            json.push(',');
        }
        write_family_json(json, family);
    }
    json.push_str("\n  ]\n}\n");
}

fn write_class_header(json: &mut String, grade: Bigrade, terms: &[BipersistenceTerm]) {
    write!(
        json,
        "\n    {{\"base\":[{},{}],\"class\":[",
        grade.scale(),
        grade.density(),
    )
    .expect("writing to a string cannot fail");
    for (position, term) in terms.iter().enumerate() {
        if position != 0 {
            json.push(',');
        }
        write!(json, "[{},{}]", term.basis_index, term.coefficient)
            .expect("writing to a string cannot fail");
    }
    json.push(']');
}

fn write_atlas_json(json: &mut String, atlas: &CohomologyClassAtlas) {
    write_class_header(json, atlas.base_grade, &atlas.base_class);
    json.push_str(",\"extensions\":[");
    for (position, extension) in atlas.extensions.iter().enumerate() {
        if position != 0 {
            json.push(',');
        }
        write!(
            json,
            "{{\"grade\":[{},{}],\"kind\":\"{}\",\"ambiguity_rank\":{}}}",
            extension.grade.scale(),
            extension.grade.density(),
            extension_kind(extension.kind),
            extension.ambiguity.len(),
        )
        .expect("writing to a string cannot fail");
    }
    write!(json, "],\"region_count\":{}}}", atlas.regions.len())
        .expect("writing to a string cannot fail");
}

fn write_family_json(json: &mut String, family: &CircularCoordinateFamily) {
    write_class_header(json, family.base_grade, &family.base_class);
    json.push_str(",\"entries\":[");
    for (position, entry) in family.entries.iter().enumerate() {
        if position != 0 {
            json.push(',');
        }
        write!(
            json,
            "{{\"grade\":[{},{}],\"kind\":\"{}\",\"status\":\"{}\",\"phase\":",
            entry.grade.scale(),
            entry.grade.density(),
            extension_kind(entry.extension),
            circular_status(&entry.status),
        )
        .expect("writing to a string cannot fail");
        match entry.status.coordinate() {
            None => json.push_str("null"),
            Some(coordinate) => {
                json.push('[');
                for (phase_position, phase) in coordinate.phase.iter().enumerate() {
                    if phase_position != 0 {
                        json.push(',');
                    }
                    write!(json, "{phase}").expect("writing to a string cannot fail");
                }
                json.push(']');
            }
        }
        json.push('}');
    }
    json.push_str("]}");
}

fn circular_status(status: &CircularCoordinateFamilyStatus) -> &'static str {
    match status {
        CircularCoordinateFamilyStatus::NotAttempted => "not_attempted",
        CircularCoordinateFamilyStatus::LiftFailed => "lift_failed",
        CircularCoordinateFamilyStatus::SolveFailed => "solve_failed",
        CircularCoordinateFamilyStatus::Success(_) => "success",
    }
}

fn extension_kind(kind: ClassExtensionKind) -> &'static str {
    match kind {
        ClassExtensionKind::Unique => "unique",
        ClassExtensionKind::Ambiguous => "ambiguous",
        ClassExtensionKind::NoExtension => "no_extension",
    }
}
