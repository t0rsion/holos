use crate::{MODULUS_LIMIT, ProofBar, ProofError, ProofLimits, Reader, is_prime};

use super::model::{
    DecodedPersistentClass, PersistenceCycleTerm, PersistenceTriangleTerm, PersistentCocycleTerm,
    PersistentCriticalPair,
};
use crate::proof::{Graph, PersistentSourceEdge};

pub(super) const MAGIC: &[u8; 8] = b"HOLOSPC\0";
const VERSION: u16 = 1;

pub(super) fn decode(
    bytes: &[u8],
    limits: ProofLimits,
) -> Result<DecodedPersistentClass, ProofError> {
    let (mut reader, payload_digest) = Reader::from_envelope(
        bytes,
        limits.max_bytes,
        b"",
        "persistent-class artifact is truncated or exceeds its byte limit",
        "persistent-class digest differs from its content",
    )?;
    reader.require_header(MAGIC, VERSION, "unsupported persistent-class artifact")?;
    let class = decode_payload(&mut reader, limits, payload_digest)?;
    reader.finish("persistent-class artifact has trailing payload bytes")?;
    Ok(class)
}

fn decode_payload(
    reader: &mut Reader<'_>,
    limits: ProofLimits,
    payload_digest: [u8; 32],
) -> Result<DecodedPersistentClass, ProofError> {
    let modulus = decode_modulus(reader)?;
    let (vertex_count, source, threshold) = decode_source(reader, limits)?;
    let (group_id, class_id, basis_index) = decode_identity(reader)?;
    let interval = decode_interval(reader)?;
    let scale = decode_scale(reader, interval)?;

    let mut terms = TermDecoder {
        vertex_count,
        modulus,
        limits,
        total: 0,
    };
    Ok(DecodedPersistentClass {
        source: Graph {
            vertex_count,
            edges: source,
        },
        threshold,
        modulus,
        group_id,
        class_id,
        basis_index,
        interval,
        scale,
        cocycle: terms.decode_cocycle(reader)?,
        pair: decode_pair(reader, vertex_count)?,
        cycle: terms.decode_cycle(reader)?,
        bounding_chain: terms.decode_bounding_chain(reader)?,
        payload_digest,
    })
}

fn decode_pair(
    reader: &mut Reader<'_>,
    vertex_count: usize,
) -> Result<PersistentCriticalPair, ProofError> {
    let birth = decode_edge(reader, vertex_count, "persistent-class birth edge")?;
    let death = decode_death(reader, vertex_count)?;
    Ok(PersistentCriticalPair { birth, death })
}

fn decode_modulus(reader: &mut Reader<'_>) -> Result<u32, ProofError> {
    let modulus = reader.u32()?;
    if !is_prime(u64::from(modulus)) || u64::from(modulus) >= MODULUS_LIMIT {
        return Err(ProofError::new(
            "persistent-class modulus is not a supported prime",
        ));
    }
    Ok(modulus)
}

fn decode_source(
    reader: &mut Reader<'_>,
    limits: ProofLimits,
) -> Result<(usize, Vec<PersistentSourceEdge>, Option<f64>), ProofError> {
    let vertex_count =
        reader.bounded_usize("persistent-class vertex count", limits.max_vertices)?;
    if vertex_count == 0 {
        return Err(ProofError::new("persistent-class source has no vertices"));
    }
    let count = reader.bounded_usize("persistent-class source edge count", limits.max_edges)?;
    reader.require_bytes(count, 24, "persistent-class source edges")?;
    let mut source = Vec::with_capacity(count);
    let mut previous = None;
    for _ in 0..count {
        let edge = decode_source_edge(reader, vertex_count, previous)?;
        previous = Some((edge.u, edge.v));
        source.push(edge);
    }
    let threshold = decode_threshold(reader)?;
    Ok((vertex_count, source, threshold))
}

fn decode_source_edge(
    reader: &mut Reader<'_>,
    vertex_count: usize,
    previous: Option<(usize, usize)>,
) -> Result<PersistentSourceEdge, ProofError> {
    let u = reader.usize()?;
    let v = reader.usize()?;
    let value = f64::from_bits(reader.u64()?);
    if u >= v
        || v >= vertex_count
        || !value.is_finite()
        || value.is_sign_negative()
        || previous.is_some_and(|edge| edge >= (u, v))
    {
        return Err(ProofError::new(
            "persistent-class source edges are not canonical",
        ));
    }
    Ok(PersistentSourceEdge { u, v, value })
}

fn decode_threshold(reader: &mut Reader<'_>) -> Result<Option<f64>, ProofError> {
    let threshold = match reader.u8()? {
        0 => None,
        1 => Some(f64::from_bits(reader.u64()?)),
        _ => {
            return Err(ProofError::new("persistent-class threshold tag is invalid"));
        }
    };
    if threshold.is_some_and(|value| value.is_nan() || value.is_sign_negative()) {
        return Err(ProofError::new(
            "persistent-class threshold is not canonical",
        ));
    }
    Ok(threshold)
}

fn decode_identity(reader: &mut Reader<'_>) -> Result<([u8; 32], [u8; 32], usize), ProofError> {
    Ok((reader.array32()?, reader.array32()?, reader.usize()?))
}

fn decode_interval(reader: &mut Reader<'_>) -> Result<ProofBar, ProofError> {
    let interval = ProofBar {
        dimension: 1,
        birth: f64::from_bits(reader.u64()?),
        death: f64::from_bits(reader.u64()?),
    };
    if !interval.birth.is_finite()
        || interval.birth.is_sign_negative()
        || interval.death.is_nan()
        || interval.death <= interval.birth
    {
        return Err(ProofError::new(
            "persistent-class interval is not canonical",
        ));
    }
    Ok(interval)
}

fn decode_scale(reader: &mut Reader<'_>, interval: ProofBar) -> Result<f64, ProofError> {
    let scale = f64::from_bits(reader.u64()?);
    if !scale.is_finite()
        || scale.is_sign_negative()
        || scale < interval.birth
        || scale >= interval.death
    {
        return Err(ProofError::new(
            "persistent-class representative scale is outside its interval",
        ));
    }
    Ok(scale)
}

struct TermDecoder {
    vertex_count: usize,
    modulus: u32,
    limits: ProofLimits,
    total: usize,
}

impl TermDecoder {
    fn decode_count(
        &mut self,
        reader: &mut Reader<'_>,
        label: &str,
        maximum: usize,
    ) -> Result<usize, ProofError> {
        let count = reader.bounded_usize(label, maximum)?;
        self.total = self
            .total
            .checked_add(count)
            .ok_or_else(|| ProofError::new("persistent-class term count overflows"))?;
        if self.total > self.limits.max_terms {
            return Err(ProofError::new(
                "persistent-class terms exceed their total limit",
            ));
        }
        Ok(count)
    }

    fn decode_cocycle(
        &mut self,
        reader: &mut Reader<'_>,
    ) -> Result<Vec<PersistentCocycleTerm>, ProofError> {
        let count = self.decode_count(
            reader,
            "persistent-class cocycle term count",
            self.limits.max_terms,
        )?;
        let terms = self.decode_edges(
            reader,
            count,
            "persistent-class cocycle",
            |u, v, coefficient| PersistentCocycleTerm { u, v, coefficient },
        )?;
        if terms[0].coefficient != 1 {
            return Err(ProofError::new(
                "persistent-class cocycle is not normalized",
            ));
        }
        Ok(terms)
    }

    fn decode_cycle(
        &mut self,
        reader: &mut Reader<'_>,
    ) -> Result<Vec<PersistenceCycleTerm>, ProofError> {
        let count = self.decode_count(
            reader,
            "persistent-class cycle term count",
            self.limits.max_terms,
        )?;
        self.decode_edges(
            reader,
            count,
            "persistent-class cycle",
            |u, v, coefficient| PersistenceCycleTerm { u, v, coefficient },
        )
    }

    fn decode_edges<T>(
        &self,
        reader: &mut Reader<'_>,
        count: usize,
        name: &str,
        term: impl Fn(usize, usize, u32) -> T,
    ) -> Result<Vec<T>, ProofError> {
        if count == 0 {
            return Err(ProofError::new(format!("{name} has no terms")));
        }
        reader.require_bytes(count, 20, &format!("{name} terms"))?;
        let mut terms = Vec::with_capacity(count);
        let mut previous = None;
        for _ in 0..count {
            let edge = decode_edge(reader, self.vertex_count, "persistent-class field edge")?;
            let coefficient = reader.u32()?;
            if coefficient == 0 || coefficient >= self.modulus {
                return Err(ProofError::new(
                    "persistent-class field coefficient is invalid",
                ));
            }
            if previous.is_some_and(|key| key >= edge) {
                return Err(ProofError::new(format!("{name} terms are not canonical")));
            }
            previous = Some(edge);
            terms.push(term(edge[0], edge[1], coefficient));
        }
        Ok(terms)
    }

    fn decode_bounding_chain(
        &mut self,
        reader: &mut Reader<'_>,
    ) -> Result<Vec<PersistenceTriangleTerm>, ProofError> {
        let count = self.decode_count(
            reader,
            "persistent-class bounding-chain term count",
            self.limits.max_triangles.min(self.limits.max_terms),
        )?;
        reader.require_bytes(count, 28, "persistent-class bounding-chain terms")?;
        let mut terms = Vec::with_capacity(count);
        let mut previous = None;
        for _ in 0..count {
            let term = self.decode_chain_term(reader, previous)?;
            previous = Some(term.vertices);
            terms.push(term);
        }
        Ok(terms)
    }

    fn decode_chain_term(
        &self,
        reader: &mut Reader<'_>,
        previous: Option<[usize; 3]>,
    ) -> Result<PersistenceTriangleTerm, ProofError> {
        let vertices = [reader.usize()?, reader.usize()?, reader.usize()?];
        let coefficient = reader.u32()?;
        if !canonical_triangle(vertices, self.vertex_count)
            || coefficient == 0
            || coefficient >= self.modulus
            || previous.is_some_and(|triangle| triangle >= vertices)
        {
            return Err(ProofError::new(
                "persistent-class bounding-chain terms are not canonical",
            ));
        }
        Ok(PersistenceTriangleTerm {
            vertices,
            coefficient,
        })
    }
}

fn decode_edge(
    reader: &mut Reader<'_>,
    vertex_count: usize,
    name: &str,
) -> Result<[usize; 2], ProofError> {
    let u = reader.usize()?;
    let v = reader.usize()?;
    if u >= v || v >= vertex_count {
        return Err(ProofError::new(format!("{name} is not canonical")));
    }
    Ok([u, v])
}

fn decode_death(
    reader: &mut Reader<'_>,
    vertex_count: usize,
) -> Result<Option<[usize; 3]>, ProofError> {
    match reader.u8()? {
        0 => Ok(None),
        1 => decode_death_triangle(reader, vertex_count).map(Some),
        _ => Err(ProofError::new("persistent-class death tag is invalid")),
    }
}

fn decode_death_triangle(
    reader: &mut Reader<'_>,
    vertex_count: usize,
) -> Result<[usize; 3], ProofError> {
    let vertices = [reader.usize()?, reader.usize()?, reader.usize()?];
    if !canonical_triangle(vertices, vertex_count) {
        return Err(ProofError::new(
            "persistent-class death triangle is not canonical",
        ));
    }
    Ok(vertices)
}

fn canonical_triangle([u, v, w]: [usize; 3], vertex_count: usize) -> bool {
    u < v && v < w && w < vertex_count
}
