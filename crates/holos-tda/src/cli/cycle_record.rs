//! H1 homology cycle JSON records.

use std::path::Path;

use serde::Serialize;

use crate::CycleDiagram;

use super::args::Cli;
use super::output::OutputSet;

const FORMAT: &str = "holos-h1-cycles-v1";

#[derive(Serialize)]
struct CycleDocument {
    format: &'static str,
    modulus: u32,
    cycles: Vec<CycleRecord>,
}

#[derive(Serialize)]
struct CycleRecord {
    birth: f64,
    death: Option<f64>,
    essential: bool,
    birth_edge: (usize, usize),
    terms: Vec<(usize, usize, u32)>,
}

pub(super) fn validate_cycle_options(cli: &Cli) -> crate::Result<()> {
    if cli.cycles.is_none() {
        return Ok(());
    }
    if cli.dim < 1 {
        return Err(crate::Error::InvalidInput(
            "--cycles requires --dim of at least 1".into(),
        ));
    }
    if cli.collapse_edges {
        return Err(crate::Error::InvalidInput(
            "--cycles does not support --collapse-edges".into(),
        ));
    }
    Ok(())
}

pub(super) fn stage_cycles(
    outputs: &mut OutputSet,
    path: &Path,
    modulus: u32,
    result: &CycleDiagram,
) -> crate::Result<()> {
    let cycles: Vec<CycleRecord> = result
        .cycles
        .iter()
        .map(|cycle| {
            let essential = cycle.death.is_infinite();
            CycleRecord {
                birth: cycle.birth,
                death: (!essential).then_some(cycle.death),
                essential,
                birth_edge: cycle.birth_edge,
                terms: cycle
                    .terms
                    .iter()
                    .map(|term| (term.u, term.v, term.coefficient))
                    .collect(),
            }
        })
        .collect();
    let document = CycleDocument {
        format: FORMAT,
        modulus,
        cycles,
    };
    let mut bytes = serde_json::to_vec_pretty(&document).map_err(|error| {
        crate::Error::InvalidInput(format!("cannot encode H1 cycle records: {error}"))
    })?;
    bytes.push(b'\n');
    outputs.stage(path, &bytes)
}
