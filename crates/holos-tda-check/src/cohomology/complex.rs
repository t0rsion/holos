use std::collections::{BTreeMap, BTreeSet};

use crate::linear::{Vector, rref};
use crate::{ProofError, ProofLimits};

pub(super) fn adjacency(vertex_count: usize, edges: &[super::Edge]) -> Vec<BTreeSet<usize>> {
    let mut adjacency = vec![BTreeSet::new(); vertex_count];
    for edge in edges {
        adjacency[edge.u].insert(edge.v);
        adjacency[edge.v].insert(edge.u);
    }
    adjacency
}

pub(super) fn flag_dimensions(
    vertex_count: usize,
    dimension: usize,
    adjacency: &[BTreeSet<usize>],
    limits: ProofLimits,
) -> Result<Vec<Vec<Vec<usize>>>, ProofError> {
    let mut incidences = Incidences {
        dimension,
        count: 0,
        maximum: limits.max_terms,
    };
    incidences.add(0, vertex_count)?;
    let vertices = (0..vertex_count)
        .map(|vertex| vec![vertex])
        .collect::<Vec<Vec<usize>>>();
    let mut dimensions = vec![vertices];
    for current in 1..=dimension + 1 {
        let next = flag_cofacets(
            current,
            &dimensions[current - 1],
            adjacency,
            simplex_limit(current, limits),
            &mut incidences,
        )?;
        dimensions.push(next);
    }
    Ok(dimensions)
}

fn flag_cofacets(
    dimension: usize,
    simplices: &[Vec<usize>],
    adjacency: &[BTreeSet<usize>],
    maximum: usize,
    incidences: &mut Incidences,
) -> Result<Vec<Vec<usize>>, ProofError> {
    let mut next = Vec::new();
    for simplex in simplices {
        let last = simplex.last().copied().unwrap_or(0);
        for &vertex in
            adjacency[last].range((std::ops::Bound::Excluded(last), std::ops::Bound::Unbounded))
        {
            if simplex[..simplex.len() - 1]
                .iter()
                .all(|member| adjacency[*member].contains(&vertex))
            {
                if next.len() == maximum {
                    return Err(ProofError::new(format!(
                        "dimension {dimension} cohomology simplex count exceeds {maximum}"
                    )));
                }
                incidences.add(dimension, 1)?;
                let mut cofacet = simplex.clone();
                cofacet.push(vertex);
                next.push(cofacet);
            }
        }
    }
    Ok(next)
}

fn simplex_limit(dimension: usize, limits: ProofLimits) -> usize {
    match dimension {
        1 => limits.max_edges,
        2 => limits.max_triangles,
        _ => limits.max_higher_simplices,
    }
}

struct Incidences {
    dimension: usize,
    count: usize,
    maximum: usize,
}

impl Incidences {
    fn add(&mut self, dimension: usize, simplices: usize) -> Result<(), ProofError> {
        // Only the requested dimension and its cofacets contribute to the two matrices.
        if dimension < self.dimension {
            return Ok(());
        }
        self.count = simplices
            .checked_mul(dimension + 1)
            .and_then(|added| self.count.checked_add(added))
            .ok_or_else(|| ProofError::new("cohomology incidence count overflows"))?;
        if self.count > self.maximum {
            return Err(ProofError::new(
                "cohomology incidence count exceeds its limit",
            ));
        }
        Ok(())
    }
}

pub(super) fn coboundary_space(
    dimensions: &[Vec<Vec<usize>>],
    dimension: usize,
    modulus: u32,
) -> Result<Vec<Vector>, ProofError> {
    if dimension == 0 {
        return Ok(Vec::new());
    }
    let rows = image_rows(&dimensions[dimension - 1], &dimensions[dimension], modulus)?;
    Ok(rref(rows, modulus))
}

pub(super) fn simplex_positions(simplices: &[Vec<usize>]) -> BTreeMap<&[usize], usize> {
    simplices
        .iter()
        .enumerate()
        .map(|(position, simplex)| (simplex.as_slice(), position))
        .collect()
}

pub(super) fn boundary_row(
    simplex: &[usize],
    positions: &BTreeMap<&[usize], usize>,
    modulus: u32,
) -> Result<Vector, ProofError> {
    let mut row = Vector::default();
    for removed in 0..simplex.len() {
        let mut face = simplex.to_vec();
        face.remove(removed);
        let position = positions
            .get(face.as_slice())
            .copied()
            .ok_or_else(|| ProofError::new("cohomology coboundary omits a face"))?;
        row.insert_nonzero(position, sign(removed, modulus));
    }
    Ok(row)
}

fn image_rows(
    faces: &[Vec<usize>],
    simplices: &[Vec<usize>],
    modulus: u32,
) -> Result<Vec<Vector>, ProofError> {
    let positions = simplex_positions(faces);
    let mut rows = vec![Vector::default(); faces.len()];
    for (simplex_position, simplex) in simplices.iter().enumerate() {
        for removed in 0..simplex.len() {
            let mut face = simplex.clone();
            face.remove(removed);
            let position = positions
                .get(face.as_slice())
                .copied()
                .ok_or_else(|| ProofError::new("cohomology boundary omits a face"))?;
            rows[position].insert_nonzero(simplex_position, sign(removed, modulus));
        }
    }
    Ok(rows)
}

fn sign(position: usize, modulus: u32) -> u32 {
    if position % 2 == 0 { 1 } else { modulus - 1 }
}
