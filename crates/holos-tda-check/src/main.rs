#![forbid(unsafe_code)]

use std::env;
use std::fmt::Write as _;
use std::fs;
use std::io::{self, Read, Write};
use std::process::ExitCode;

use holos_tda_check::{
    BipersistenceProofLimits, CircularProofLimits, PersistentSourceEdge, ProofBar, ProofLimits,
    VerifiedExplicitSimplices, VerifiedPersistentClass, is_bipersistence, is_circular_coordinate,
    is_explicit_persistence, is_persistent_class, is_persistent_coordinate,
    verify_bipersistence_with_source, verify_circular_coordinate_with_phases,
    verify_explicit_persistence_with_simplices, verify_persistent_class,
    verify_persistent_coordinate,
};

const MAX_TOLERANCE_OPTION: &str = "--max-tolerance";

fn run() -> Result<(), String> {
    let mut arguments = env::args_os();
    let program = arguments
        .next()
        .and_then(|value| value.into_string().ok())
        .unwrap_or_else(|| "holos-check".into());
    let Some(path) = arguments.next() else {
        return Err(format!("usage: {program} ARTIFACT [ARGUMENT ...]"));
    };
    let rest: Vec<_> = arguments.collect();
    let is_help = |arg: &std::ffi::OsStr| arg == "-h" || arg == "--help";
    if is_help(&path) || matches!(rest.as_slice(), [flag] if is_help(flag)) {
        println!("{}", help(&program));
        return Ok(());
    }
    if path == "-V" || path == "--version" {
        println!("holos-check {}", env!("CARGO_PKG_VERSION"));
        return Ok(());
    }
    let read_error = |error| format!("read {path:?}: {error}");
    let file = fs::File::open(&path).map_err(read_error)?;
    let size = file.metadata().map_err(read_error)?.len();
    let (runner, bytes) = read_artifact(file, size, ProofLimits::default().max_bytes)?;
    runner(&program, &bytes, &rest)
}

fn help(program: &str) -> String {
    format!(
        "Check a holos artifact without the producer crate\n\n\
         Usage: {program} ARTIFACT [{MAX_TOLERANCE_OPTION} VALUE] [--emit MODE]\n\n\
         The format comes from the magic bytes: HOLOSBP, HOLOSPC, HOLOSPH, HOLOSCC, or\n\
         HOLOSEXP. {MAX_TOLERANCE_OPTION} applies to HOLOSBP circular families, HOLOSCC, and\n\
         HOLOSPH. It caps the declared harmonic residual tolerance (default 1e-8).\n\n\
         After verification, --emit replaces the summary.\n\n\
         HOLOSPC and HOLOSPH support these modes.\n\
         --emit cycle       Print the birth cycle.\n\
         --emit cocycle     Print the canonical cocycle at the representative scale.\n\
         --emit source      Print one u v weight row per source edge.\n\
         --emit class-json  Print the checked H1 class summary as one JSON object.\n\
         HOLOSBP supports only --emit source.\n\n\
         In class-json, null marks an omitted threshold. The string \"inf\" marks\n\
         an infinite threshold or death.\n\n\
         For HOLOSEXP, --emit diagram prints dim,birth,death as CSV.\n\
         --emit simplices prints a comment with --dim and --modulus, then the\n\
         grade and vertex labels of each stored simplex.\n\n\
         For HOLOSCC and HOLOSPH, these modes use the first active graph.\n\
         --emit phases            Print vertex phase rows.\n\
         --emit component-phases  Print vertex root phase rows.\n\n\
         For HOLOSCC with a unique nonzero continuation, --emit continued-phases\n\
         and --emit continued-component-phases use the same formats on the\n\
         second graph.\n\n\
         The root is the smallest vertex label in each active component.\n\
         Phases are in turns in [0, 1). Each root has phase zero.\n\n\
         Cycle and cocycle rows give u v coefficient with u < v. Coefficients are\n\
         residues modulo the checked prime. The rows omit the scale and modulus.\n\
         To reuse the cocycle with holos circular, set --at and --modulus to the\n\
         values in the summary. For modulus two, also supply --integral-lift FILE.\n\n\
         Source output starts with '# vertex-count N' and includes all stored\n\
         edges, even above the threshold. Cycle, cocycle, and phase rows have\n\
         no header.\n\n\
         The exit status is 0 when the check passes and 1 otherwise."
    )
}

type ArtifactProbe = fn(&[u8]) -> bool;
type ArtifactRunner = fn(&str, &[u8], &[std::ffi::OsString]) -> Result<(), String>;

const ARTIFACTS: &[(ArtifactProbe, ArtifactRunner)] = &[
    (is_bipersistence, run_bipersistence),
    (is_persistent_coordinate, run_persistent_coordinate),
    (is_persistent_class, run_persistent_class),
    (is_circular_coordinate, run_circular),
    (is_explicit_persistence, run_explicit),
];

fn read_artifact(
    mut input: impl Read,
    size: u64,
    max_bytes: usize,
) -> Result<(ArtifactRunner, Vec<u8>), String> {
    let limit = max_bytes as u64;
    let too_large = || format!("artifact exceeds the limit of {max_bytes} bytes");
    if size > limit {
        return Err(too_large());
    }
    let mut bytes = Vec::new();
    let read_error = |error| format!("read artifact: {error}");
    input
        .by_ref()
        .take(8)
        .read_to_end(&mut bytes)
        .map_err(read_error)?;
    let runner = ARTIFACTS
        .iter()
        .find_map(|(probe, runner)| probe(&bytes).then_some(*runner))
        .ok_or("the artifact envelope is not recognized")?;
    // A stream can grow after the metadata check or report no length.
    let remaining = limit.saturating_sub(bytes.len() as u64);
    input
        .take(remaining.saturating_add(1))
        .read_to_end(&mut bytes)
        .map_err(read_error)?;
    if bytes.len() > max_bytes {
        return Err(too_large());
    }
    Ok((runner, bytes))
}

fn run_bipersistence(
    program: &str,
    bytes: &[u8],
    rest: &[std::ffi::OsString],
) -> Result<(), String> {
    let (print_source, rest) = match parse_output(rest) {
        Some((Output::Summary, rest)) => (false, rest),
        Some((Output::Source, rest)) => (true, rest),
        _ => return Err("bipersistence supports only --emit source".into()),
    };
    let limits = bipersistence_limits(program, rest)?;
    let (checked, edges) =
        verify_bipersistence_with_source(bytes, limits).map_err(|error| error.to_string())?;
    if print_source {
        return emit_source_rows(checked.vertices, &edges);
    }
    println!(
        "verified degree-Rips H1 bipersistence over Z/{} on {} vertices, {} edges, a {} by {} grid, {} cover maps, {} rectangle claims, {} connected-region claims, {} class atlases, and {} circular families ({} successful, {} lift failures, {} solve failures, {} not attempted)",
        checked.modulus,
        checked.vertices,
        checked.edges,
        checked.scales,
        checked.density_levels,
        checked.cover_maps,
        checked.rectangles,
        checked.regions,
        checked.class_atlases,
        checked.circular_families,
        checked.circular_family_successes,
        checked.circular_family_lift_failures,
        checked.circular_family_solve_failures,
        checked.circular_family_not_attempted,
    );
    Ok(())
}

fn bipersistence_limits(
    program: &str,
    rest: &[std::ffi::OsString],
) -> Result<BipersistenceProofLimits, String> {
    let max_tolerance = parse_max_tolerance(program, "bipersistence", rest)?;
    let mut limits = BipersistenceProofLimits::default();
    limits.circular.max_tolerance = max_tolerance;
    Ok(limits)
}

fn run_circular(program: &str, bytes: &[u8], rest: &[std::ffi::OsString]) -> Result<(), String> {
    let (output, rest) = match parse_output(rest) {
        Some((Output::Summary, rest)) => (None, rest),
        Some((Output::Phases(state, columns), rest)) => (Some((state, columns)), rest),
        _ => {
            return Err(
                "use --emit once with phases, component-phases, continued-phases, \
                        or continued-component-phases"
                    .into(),
            );
        }
    };
    let max_tolerance = parse_max_tolerance(program, "a circular coordinate", rest)?;
    let mut limits = CircularProofLimits::default();
    limits.max_tolerance = max_tolerance;
    let checked =
        verify_circular_coordinate_with_phases(bytes, limits).map_err(|error| error.to_string())?;
    if let Some((state, columns)) = output {
        let phases = match state {
            PhaseState::Source => checked.source,
            PhaseState::Continued => checked
                .continued
                .ok_or("continued phases require a unique nonzero continuation")?,
        };
        return emit_phases(phases.component_phases(), columns);
    }
    let checked = checked.summary;
    println!(
        "verified {} circular coordinates over Z/{} on {} states and {} active edges at scale {} with maximum relative residual {}, divisibilities {:?}, and continuation {:?}",
        checked.coordinates,
        checked.modulus,
        checked.states,
        checked.edges,
        checked.scale,
        checked.max_relative_residual,
        checked.divisibilities,
        checked.continuation,
    );
    Ok(())
}

type ClassOutput = fn(&VerifiedPersistentClass) -> Result<(), String>;

enum Output {
    Summary,
    Class(ClassOutput),
    Source,
    Phases(PhaseState, PhaseColumns),
}

enum PhaseState {
    Source,
    Continued,
}

enum PhaseColumns {
    Vertex,
    Component,
}

fn parse_output(rest: &[std::ffi::OsString]) -> Option<(Output, &[std::ffi::OsString])> {
    let (output, other) = match rest {
        [flag, value, other @ ..] if flag == "--emit" => (parse_emit(value)?, other),
        [other @ .., flag, value] if flag == "--emit" => (parse_emit(value)?, other),
        _ => (Output::Summary, rest),
    };
    if other.iter().any(|arg| arg == "--emit") {
        return None;
    }
    Some((output, other))
}

fn parse_emit(value: &std::ffi::OsStr) -> Option<Output> {
    use PhaseColumns::{Component, Vertex};
    use PhaseState::{Continued, Source};

    match value.to_str() {
        Some("cycle") => Some(Output::Class(emit_cycle)),
        Some("cocycle") => Some(Output::Class(emit_cocycle)),
        Some("class-json") => Some(Output::Class(emit_class_json)),
        Some("phases") => Some(Output::Phases(Source, Vertex)),
        Some("component-phases") => Some(Output::Phases(Source, Component)),
        Some("continued-phases") => Some(Output::Phases(Continued, Vertex)),
        Some("continued-component-phases") => Some(Output::Phases(Continued, Component)),
        Some("source") => Some(Output::Source),
        _ => None,
    }
}

fn emit_rows(write: impl FnOnce(&mut dyn Write) -> io::Result<()>) -> Result<(), String> {
    let mut out = io::BufWriter::new(io::stdout().lock());
    write(&mut out)
        .and_then(|()| out.flush())
        .map_err(|error| format!("write stdout: {error}"))
}

fn emit_phases(
    phases: impl Iterator<Item = (usize, f64)>,
    columns: PhaseColumns,
) -> Result<(), String> {
    emit_rows(|out| {
        for (vertex, (root, phase)) in phases.enumerate() {
            match columns {
                PhaseColumns::Vertex => writeln!(out, "{vertex} {phase}")?,
                PhaseColumns::Component => writeln!(out, "{vertex} {root} {phase}")?,
            }
        }
        Ok(())
    })
}

fn emit_cycle(class: &VerifiedPersistentClass) -> Result<(), String> {
    emit_rows(|out| {
        for edge in class.cycle() {
            writeln!(out, "{} {} {}", edge.u(), edge.v(), edge.coefficient())?;
        }
        Ok(())
    })
}

fn emit_cocycle(class: &VerifiedPersistentClass) -> Result<(), String> {
    emit_rows(|out| {
        for edge in class.cocycle() {
            writeln!(out, "{} {} {}", edge.u(), edge.v(), edge.coefficient())?;
        }
        Ok(())
    })
}

fn emit_source(class: &VerifiedPersistentClass) -> Result<(), String> {
    emit_source_rows(class.vertex_count(), class.source())
}

fn emit_source_rows(vertices: usize, edges: &[PersistentSourceEdge]) -> Result<(), String> {
    emit_rows(|out| {
        writeln!(out, "# vertex-count {vertices}")?;
        for edge in edges {
            writeln!(out, "{} {} {}", edge.u(), edge.v(), edge.value())?;
        }
        Ok(())
    })
}

fn run_persistent_class(
    program: &str,
    bytes: &[u8],
    rest: &[std::ffi::OsString],
) -> Result<(), String> {
    let emit: Option<ClassOutput> = match parse_output(rest) {
        Some((Output::Summary, [])) => None,
        Some((Output::Class(emit), [])) => Some(emit),
        Some((Output::Source, [])) => Some(emit_source),
        _ => {
            return Err(format!(
                "usage for a persistent H1 class: {program} ARTIFACT [--emit cycle|cocycle|source|class-json]"
            ));
        }
    };
    let checked = verify_persistent_class(bytes, ProofLimits::default())
        .map_err(|error| error.to_string())?;
    if let Some(emit) = emit {
        return emit(&checked);
    }
    println!(
        "verified persistent H1 class over Z/{} on {} vertices and {} source edges \
         at scale {} with {} cycle terms and {} chain terms",
        checked.modulus(),
        checked.vertex_count(),
        checked.source().len(),
        checked.scale(),
        checked.cycle().len(),
        checked.bounding_chain().len(),
    );
    println!("{}", class_summary(&checked));
    Ok(())
}

fn class_summary(class: &VerifiedPersistentClass) -> String {
    format!(
        "{}, space {}, basis {}, multiplicity {}, class ID {}",
        interval_summary(class.interval(), class.threshold()),
        class.space_index(),
        class.basis_index(),
        class.interval_multiplicity(),
        hex_id(class.class_id()),
    )
}

fn hex_id(id: &[u8; 32]) -> String {
    let mut hex = String::with_capacity(2 * id.len());
    for byte in id {
        write!(hex, "{byte:02x}").expect("writing to a string cannot fail");
    }
    hex
}

fn scale_label(value: f64, infinity: &str) -> String {
    if value.is_finite() {
        value.to_string()
    } else {
        infinity.to_string()
    }
}

fn interval_summary(interval: ProofBar, threshold: Option<f64>) -> String {
    let scale = |value| scale_label(value, "infinity");
    let death = scale(interval.death);
    let threshold = threshold.map_or_else(|| "none".to_string(), scale);
    format!(
        "interval [{}, {death}), threshold {threshold}",
        interval.birth
    )
}

fn emit_class_json(class: &VerifiedPersistentClass) -> Result<(), String> {
    let interval = class.interval();
    let scale = |value| scale_label(value, "\"inf\"");
    let threshold = class.threshold().map_or_else(|| "null".to_string(), scale);
    emit_rows(|out| {
        writeln!(
            out,
            concat!(
                r#"{{"format":"holos-checked-h1-v1","vertex_count":{},"edge_count":{},"modulus":{},"#,
                r#""threshold":{},"birth":{},"death":{},"scale":{},"#,
                r#""space_index":{},"multiplicity":{},"basis_index":{},"#,
                r#""group_id":"{}","class_id":"{}"}}"#,
            ),
            class.vertex_count(),
            class.source().len(),
            class.modulus(),
            threshold,
            interval.birth,
            scale(interval.death),
            class.scale(),
            class.space_index(),
            class.interval_multiplicity(),
            class.basis_index(),
            hex_id(class.group_id()),
            hex_id(class.class_id()),
        )
    })
}

fn run_persistent_coordinate(
    program: &str,
    bytes: &[u8],
    rest: &[std::ffi::OsString],
) -> Result<(), String> {
    let (output, rest) = parse_output(rest)
        .filter(|(output, _)| !matches!(output, Output::Phases(PhaseState::Continued, _)))
        .ok_or(
            "use --emit once with cycle, cocycle, class-json, phases, component-phases, or source",
        )?;
    let max_tolerance = parse_max_tolerance(program, "a persistent circular coordinate", rest)?;
    let mut limits = CircularProofLimits::default();
    limits.max_tolerance = max_tolerance;
    let checked = verify_persistent_coordinate(bytes, limits).map_err(|error| error.to_string())?;
    match output {
        Output::Class(emit) => return emit(checked.class()),
        Output::Source => return emit_source(checked.class()),
        Output::Phases(_, columns) => return emit_phases(checked.component_phases(), columns),
        Output::Summary => {}
    }
    println!(
        "verified persistent circular coordinate over Z/{} on {} vertices with {} active edges at scale {} using multiplier {}, divisibility {}, and relative residual {}",
        checked.modulus(),
        checked.vertex_count(),
        checked.active_edges(),
        checked.scale(),
        checked.field_multiplier(),
        checked.divisibility(),
        checked.relative_residual(),
    );
    println!("{}", class_summary(checked.class()));
    Ok(())
}

fn parse_max_tolerance(
    program: &str,
    artifact: &str,
    rest: &[std::ffi::OsString],
) -> Result<f64, String> {
    let usage = format!("usage for {artifact}: {program} ARTIFACT [{MAX_TOLERANCE_OPTION} VALUE]");
    let [option, value] = rest else {
        return if rest.is_empty() {
            Ok(CircularProofLimits::default().max_tolerance)
        } else {
            Err(usage)
        };
    };
    if option.as_os_str() != std::ffi::OsStr::new(MAX_TOLERANCE_OPTION) {
        return Err(usage);
    }
    let value = value.as_os_str().to_str().ok_or_else(|| {
        format!("{MAX_TOLERANCE_OPTION} must be a finite number greater than zero")
    })?;
    let tolerance = value
        .parse::<f64>()
        .map_err(|_| format!("{MAX_TOLERANCE_OPTION} must be a finite number greater than zero"))?;
    if !tolerance.is_finite() || tolerance <= 0.0 {
        return Err(format!(
            "{MAX_TOLERANCE_OPTION} must be a finite number greater than zero"
        ));
    }
    Ok(tolerance)
}

enum ExplicitOutput {
    Summary,
    Diagram,
    Simplices,
}

impl ExplicitOutput {
    fn parse(args: &[std::ffi::OsString]) -> Option<Self> {
        match args {
            [] => Some(Self::Summary),
            [flag, mode] if flag == "--emit" => match mode.to_str()? {
                "diagram" => Some(Self::Diagram),
                "simplices" => Some(Self::Simplices),
                _ => None,
            },
            _ => None,
        }
    }
}

fn run_explicit(program: &str, bytes: &[u8], rest: &[std::ffi::OsString]) -> Result<(), String> {
    let mode = ExplicitOutput::parse(rest)
        .ok_or_else(|| format!("usage: {program} CERTIFICATE [--emit diagram|simplices]"))?;
    let (checked, simplices) =
        verify_explicit_persistence_with_simplices(bytes, ProofLimits::default())
            .map_err(|error| error.to_string())?;
    match mode {
        ExplicitOutput::Diagram => return emit_explicit_diagram(&checked.bars),
        ExplicitOutput::Simplices => {
            return emit_simplices(&simplices, checked.max_homology_dimension, checked.modulus);
        }
        ExplicitOutput::Summary => {}
    }
    println!(
        "verified explicit persistence through dimension {} over Z/{} with {} vertices, {} simplices, {} change columns, {} change terms, and {} bars",
        checked.max_homology_dimension,
        checked.modulus,
        checked.vertices,
        checked.simplex_counts.iter().sum::<usize>(),
        checked.change_columns,
        checked.change_terms,
        checked.bars.len(),
    );
    Ok(())
}

fn emit_explicit_diagram(bars: &[ProofBar]) -> Result<(), String> {
    emit_rows(|out| {
        writeln!(out, "dim,birth,death")?;
        for bar in bars {
            writeln!(out, "{},{},{}", bar.dimension, bar.birth, bar.death)?;
        }
        Ok(())
    })
}

fn emit_simplices(
    simplices: &VerifiedExplicitSimplices,
    dimension: usize,
    modulus: u32,
) -> Result<(), String> {
    emit_rows(|out| {
        writeln!(out, "# --dim {dimension} --modulus {modulus}")?;
        for (grade, vertices) in simplices.rows() {
            write!(out, "{grade}")?;
            for vertex in vertices {
                write!(out, " {vertex}")?;
            }
            writeln!(out)?;
        }
        Ok(())
    })
}

fn main() -> ExitCode {
    match run() {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("{error}");
            ExitCode::FAILURE
        }
    }
}

#[cfg(test)]
#[path = "main/tests.rs"]
mod tests;
