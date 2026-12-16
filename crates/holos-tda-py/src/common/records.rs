//! Shared Python record conversions.

use std::fmt::Write as _;

use holos_tda::{Cocycle, CocycleTerm};

use super::core::*;
use super::types::*;

/// pyo3 converts essential death `f64::INFINITY` to `math.inf`.
pub(crate) fn to_bars(mut diagram: holos_tda::Diagram) -> Bars {
    diagram.canonicalize();
    diagram
        .bars
        .into_iter()
        .map(|b| (b.dim, b.birth, b.death))
        .collect()
}

pub(crate) fn to_explained(explained: ExplainedDiagram) -> holos_tda::Result<Explained> {
    let bars = to_bars(explained.diagram);
    let classes = explained
        .spaces
        .into_iter()
        .flat_map(|space| space.basis)
        .map(|class| class_record(&class))
        .collect::<holos_tda::Result<Vec<_>>>()?;
    Ok((bars, classes))
}

pub(crate) fn hex_digest(digest: &[u8; 32]) -> String {
    let mut result = String::with_capacity(64);
    for byte in digest {
        write!(&mut result, "{byte:02x}").expect("writing to a String cannot fail");
    }
    result
}

fn parse_digest(value: &str, label: &str) -> holos_tda::Result<[u8; 32]> {
    if value.len() != 64 {
        return Err(holos_tda::Error::InvalidInput(format!(
            "persistent class {label} must contain 64 hexadecimal characters"
        )));
    }
    if !value.bytes().all(|byte| byte.is_ascii_hexdigit()) {
        return Err(holos_tda::Error::InvalidInput(format!(
            "persistent class {label} is not hexadecimal"
        )));
    }
    let mut digest = [0u8; 32];
    for (index, byte) in digest.iter_mut().enumerate() {
        let start = index * 2;
        *byte = u8::from_str_radix(&value[start..start + 2], 16).expect("two hexadecimal digits");
    }
    Ok(digest)
}

fn record_cocycle(rows: CocycleRows, modulus: u32, scale: f64) -> holos_tda::Result<Cocycle> {
    // The canonical comparison checks the supplied order, orientation, and coefficients.
    let mut terms = Vec::with_capacity(rows.len());
    for (u, v, coefficient) in rows {
        let coefficient = u32::try_from(coefficient).map_err(|_| {
            holos_tda::Error::InvalidInput(format!(
                "persistent class coefficient {coefficient} is outside the u32 range"
            ))
        })?;
        terms.push(CocycleTerm { u, v, coefficient });
    }
    Ok(Cocycle {
        modulus,
        scale,
        terms,
    })
}

pub(crate) fn persistent_class_from_input(
    input: PersistentClassInput,
) -> holos_tda::Result<PersistentClass> {
    let (
        birth,
        death,
        modulus,
        scale,
        terms,
        (group_id, class_id, basis_index, source_digest, class_digest),
        (provenance_birth, provenance_death, provenance_modulus, provenance_scale),
    ) = input;
    let group_id = parse_digest(&group_id, "class space identifier")?;
    let class_id = parse_digest(&class_id, "class identifier")?;
    let source_graph_digest = parse_digest(&source_digest, "graph digest")?;
    let class_digest = parse_digest(&class_digest, "class identity digest")?;
    let interval = |birth, death: Option<f64>| Bar {
        dim: 1,
        birth,
        death: death.unwrap_or(f64::INFINITY),
    };
    let provenance = PersistentClassProvenance::from_parts(
        source_graph_digest,
        class_digest,
        interval(provenance_birth, provenance_death),
        provenance_modulus,
        provenance_scale,
    );
    Ok(PersistentClass {
        id: BasisClassId::from_bytes(class_id),
        group_id: IntervalGroupId::from_bytes(group_id),
        basis_index,
        interval: interval(birth, death),
        cocycle: record_cocycle(terms, modulus, scale)?,
        provenance: Some(provenance),
    })
}

pub(crate) fn class_record(class: &PersistentClass) -> holos_tda::Result<ScalarClassRecord> {
    let provenance = class.provenance.as_ref().ok_or_else(|| {
        holos_tda::Error::InvalidInput(
            "scalar persistence class has no interval-bound provenance".into(),
        )
    })?;
    let death = (!class.interval.is_essential()).then_some(class.interval.death);
    let terms = class
        .cocycle
        .terms
        .iter()
        .map(|term| (term.u, term.v, term.coefficient))
        .collect();
    Ok((
        class.group_id.to_string(),
        class.id.to_string(),
        class.basis_index,
        class.interval.birth,
        death,
        class.cocycle.modulus,
        class.cocycle.scale,
        terms,
        hex_digest(provenance.source_graph_digest()),
        hex_digest(provenance.class_digest()),
    ))
}
