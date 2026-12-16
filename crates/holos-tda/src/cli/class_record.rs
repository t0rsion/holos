//! Persistent-class JSON records shared by computation and circular input.

use std::fmt::Write as _;
use std::path::Path;

use serde::{Deserialize, Serialize};

use crate::{
    Bar, BasisClassId, Cocycle, CocycleTerm, ExplainedDiagram, IntervalGroupId, PersistentClass,
    PersistentClassProvenance,
};

use super::input::read_bounded_artifact;
use super::output::OutputSet;

const FORMAT: &str = "holos-h1-class-spaces-v2";
const PROVENANCE_SCHEMA: &str = "holos-persistent-class-source-v1";

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct ClassDocument {
    format: String,
    spaces: Vec<SpaceRecord>,
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct SpaceRecord {
    id: String,
    birth: f64,
    death: Option<f64>,
    essential: bool,
    multiplicity: usize,
    basis: Vec<BasisRecord>,
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct BasisRecord {
    id: String,
    index: usize,
    modulus: u32,
    scale: f64,
    terms: Vec<(usize, usize, u32)>,
    provenance: Option<ProvenanceRecord>,
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct ProvenanceRecord {
    schema: String,
    active_graph_digest: String,
    class_digest: String,
    interval: (usize, f64, Option<f64>),
    birth: f64,
    death: Option<f64>,
    modulus: u32,
    scale: f64,
}

pub(super) fn stage_representatives(
    outputs: &mut OutputSet,
    path: &Path,
    explained: &ExplainedDiagram,
) -> crate::Result<()> {
    let document = ClassDocument {
        format: FORMAT.to_string(),
        spaces: explained.spaces.iter().map(space_record).collect(),
    };
    let mut bytes = serde_json::to_vec_pretty(&document).map_err(|error| {
        crate::Error::InvalidInput(format!("cannot encode H1 class records: {error}"))
    })?;
    bytes.push(b'\n');
    outputs.stage(path, &bytes)
}

pub(super) fn list_classes(cli: super::args::ListClassesCli) -> crate::Result<()> {
    let document = read_class_document(&cli.file, cli.max_artifact_bytes)?;
    let mut rows = String::new();
    for (i, space) in document.spaces.iter().enumerate() {
        validate_space(space)?;
        let death = space
            .death
            .map_or_else(|| "infinity".to_owned(), |d| d.to_string());
        for j in 0..space.basis.len() {
            let class = class_at(space, j)?;
            writeln!(
                rows,
                "--space {i} --basis {j}  interval [{}, {death})  Z/{}  scale {}  class ID {}",
                space.birth, class.cocycle.modulus, class.cocycle.scale, class.id
            )
            .expect("writing to a string cannot fail");
        }
    }
    if rows.is_empty() {
        eprintln!("No persistent H1 classes in {}", cli.file.display());
    } else {
        print!("{rows}");
    }
    Ok(())
}

pub(super) fn read_persistent_class(
    path: &Path,
    space_index: usize,
    basis_index: usize,
    maximum_bytes: usize,
) -> crate::Result<PersistentClass> {
    let document = read_class_document(path, maximum_bytes)?;
    let space = document.spaces.get(space_index).ok_or_else(|| {
        crate::Error::InvalidInput(format!(
            "persistent class space index {space_index} is outside 0..{}",
            document.spaces.len()
        ))
    })?;
    validate_space(space)?;
    class_at(space, basis_index)
}

fn read_class_document(path: &Path, maximum_bytes: usize) -> crate::Result<ClassDocument> {
    let bytes = read_bounded_artifact(path, maximum_bytes, "persistent class record")?;
    let document: ClassDocument = serde_json::from_slice(&bytes).map_err(|error| {
        crate::Error::InvalidInput(format!(
            "persistent class record {} is invalid JSON: {error}",
            path.display()
        ))
    })?;
    if document.format != FORMAT {
        return Err(crate::Error::InvalidInput(format!(
            "persistent class record format must be {FORMAT}"
        )));
    }
    Ok(document)
}

fn class_at(space: &SpaceRecord, basis_index: usize) -> crate::Result<PersistentClass> {
    let basis = space.basis.get(basis_index).ok_or_else(|| {
        crate::Error::InvalidInput(format!(
            "persistent class basis index {basis_index} is outside 0..{}",
            space.basis.len()
        ))
    })?;
    if basis.index != basis_index {
        return Err(crate::Error::InvalidInput(format!(
            "persistent class basis position {basis_index} declares index {}",
            basis.index
        )));
    }
    build_persistent_class(space, basis, basis_index)
}

fn build_persistent_class(
    space: &SpaceRecord,
    basis: &BasisRecord,
    basis_index: usize,
) -> crate::Result<PersistentClass> {
    let interval = Bar {
        dim: 1,
        birth: space.birth,
        death: space.death.unwrap_or(f64::INFINITY),
    };
    let provenance = parse_provenance(basis)?;
    let class_id = BasisClassId::from_bytes(parse_digest(&basis.id, "class id")?);
    let group_id = IntervalGroupId::from_bytes(parse_digest(&space.id, "class space id")?);
    let terms = basis
        .terms
        .iter()
        .map(|&(u, v, coefficient)| CocycleTerm { u, v, coefficient })
        .collect();
    let class = PersistentClass {
        id: class_id,
        group_id,
        basis_index,
        interval,
        cocycle: Cocycle {
            modulus: basis.modulus,
            scale: basis.scale,
            terms,
        },
        provenance: Some(provenance),
    };
    provenance.validate_metadata(*class_id.as_bytes(), interval, &class.cocycle)?;
    class.validate_id()?;
    Ok(class)
}

fn space_record(space: &crate::PersistentClassSpace) -> SpaceRecord {
    SpaceRecord {
        id: space.id.to_string(),
        birth: space.interval.birth,
        death: finite_death(space.interval),
        essential: space.interval.is_essential(),
        multiplicity: space.basis.len(),
        basis: space.basis.iter().map(basis_record).collect(),
    }
}

fn basis_record(class: &PersistentClass) -> BasisRecord {
    BasisRecord {
        id: class.id.to_string(),
        index: class.basis_index,
        modulus: class.cocycle.modulus,
        scale: class.cocycle.scale,
        terms: class
            .cocycle
            .terms
            .iter()
            .map(|term| (term.u, term.v, term.coefficient))
            .collect(),
        provenance: class.provenance().map(|provenance| ProvenanceRecord {
            schema: PROVENANCE_SCHEMA.to_string(),
            active_graph_digest: hex_digest(provenance.source_graph_digest()),
            class_digest: hex_digest(provenance.class_digest()),
            interval: (
                provenance.interval().dim,
                provenance.interval().birth,
                finite_death(provenance.interval()),
            ),
            birth: provenance.interval().birth,
            death: finite_death(provenance.interval()),
            modulus: provenance.modulus(),
            scale: provenance.scale(),
        }),
    }
}

fn validate_space(space: &SpaceRecord) -> crate::Result<()> {
    if space.essential != space.death.is_none() {
        return Err(crate::Error::InvalidInput(
            "persistent class space has inconsistent essential status".into(),
        ));
    }
    if space.multiplicity != space.basis.len() {
        return Err(crate::Error::InvalidInput(
            "persistent class space multiplicity differs from its basis".into(),
        ));
    }
    Ok(())
}

fn parse_provenance(basis: &BasisRecord) -> crate::Result<PersistentClassProvenance> {
    let provenance = basis.provenance.as_ref().ok_or_else(|| {
        crate::Error::InvalidInput(
            "selected persistent class has no scalar source provenance".into(),
        )
    })?;
    let (dim, birth, death) = provenance.interval;
    if provenance.schema != PROVENANCE_SCHEMA
        || birth.to_bits() != provenance.birth.to_bits()
        || death.map(f64::to_bits) != provenance.death.map(f64::to_bits)
    {
        return Err(crate::Error::InvalidInput(
            "persistent class provenance differs from its class record".into(),
        ));
    }
    Ok(PersistentClassProvenance::from_parts(
        parse_digest(&provenance.active_graph_digest, "active graph digest")?,
        parse_digest(&provenance.class_digest, "class digest")?,
        Bar {
            dim,
            birth,
            death: death.unwrap_or(f64::INFINITY),
        },
        provenance.modulus,
        provenance.scale,
    ))
}

fn parse_digest(value: &str, label: &str) -> crate::Result<[u8; 32]> {
    if value.len() != 64
        || !value
            .bytes()
            .all(|byte| byte.is_ascii_digit() || (b'a'..=b'f').contains(&byte))
    {
        return Err(crate::Error::InvalidInput(format!(
            "persistent class {label} must be 64 lowercase hexadecimal digits"
        )));
    }
    let mut digest = [0u8; 32];
    for (index, byte) in digest.iter_mut().enumerate() {
        *byte = u8::from_str_radix(&value[2 * index..2 * index + 2], 16)
            .expect("validated hexadecimal digits");
    }
    Ok(digest)
}

fn finite_death(interval: Bar) -> Option<f64> {
    interval.death.is_finite().then_some(interval.death)
}

fn hex_digest(digest: &[u8; 32]) -> String {
    let mut value = String::with_capacity(64);
    for byte in digest {
        write!(value, "{byte:02x}").expect("writing to a string cannot fail");
    }
    value
}
