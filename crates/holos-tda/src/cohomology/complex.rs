use std::collections::BTreeMap;

use crate::field::{MODULUS_LIMIT, is_prime};
use crate::linear::{SparseVector, nullspace, rref};
use crate::{Error, Result};

use super::digest::{class_id, space_id};
use super::model::*;

pub(crate) fn validate(
    vertex_count: usize,
    dimension: usize,
    scale: f64,
    modulus: u32,
    limits: CohomologyLimits,
) -> Result<()> {
    if vertex_count > limits.max_vertices {
        return Err(Error::InvalidInput(format!(
            "cohomology vertex count exceeds the limit {}",
            limits.max_vertices
        )));
    }
    if dimension > limits.max_dimension {
        return Err(Error::InvalidInput(format!(
            "cohomology dimension exceeds the limit {}",
            limits.max_dimension
        )));
    }
    checked_dimension_slots(dimension)?;
    if !scale.is_finite() || scale < 0.0 {
        return Err(Error::InvalidInput(
            "cohomology scale must be finite and non-negative".into(),
        ));
    }
    if !is_prime(modulus as u64) || u64::from(modulus) >= MODULUS_LIMIT {
        return Err(Error::InvalidInput(
            "cohomology modulus must be a supported prime".into(),
        ));
    }
    Ok(())
}

pub(crate) struct ActiveComplex {
    dimensions: Vec<Vec<Vec<usize>>>,
}

impl ActiveComplex {
    pub(crate) fn build(
        vertex_count: usize,
        max_dimension: usize,
        ordered_edges: impl IntoIterator<Item = (usize, usize)>,
        limits: CohomologyLimits,
    ) -> Result<Self> {
        let dimension_slots = checked_dimension_slots(max_dimension)?;
        if vertex_count > limits.max_simplices_per_dimension {
            return Err(Error::InvalidInput(
                "cohomology vertex simplex count exceeds its limit".into(),
            ));
        }
        if max_dimension == 0 && vertex_count > limits.max_boundary_terms {
            return Err(incidence_limit_error(limits.max_boundary_terms));
        }
        // Keep one slot for every dimension through the requested cofacet
        // dimension before allocating the graph adjacency.
        let mut dimensions = Vec::new();
        dimensions.try_reserve_exact(dimension_slots).map_err(|_| {
            Error::InvalidInput("cohomology dimension storage cannot be allocated".into())
        })?;
        let adjacency = crate::distances::upper_neighbors(vertex_count, ordered_edges);
        let vertices: Vec<_> = (0..vertex_count).map(|vertex| vec![vertex]).collect();
        dimensions.push(vertices);
        extend_dimensions(&mut dimensions, dimension_slots, &adjacency, limits)?;
        Ok(Self { dimensions })
    }

    pub(super) fn simplices(&self, dimension: usize) -> &[Vec<usize>] {
        &self.dimensions[dimension]
    }

    pub(crate) fn restriction_data(
        &self,
        dimension: usize,
        modulus: u64,
        max_boundary_terms: usize,
    ) -> Result<(&[Vec<usize>], Vec<SparseVector>)> {
        check_incidence_budget(self, dimension, max_boundary_terms)?;
        Ok((
            self.simplices(dimension),
            reduced_coboundaries(self, dimension, modulus)?,
        ))
    }
}

fn checked_dimension_slots(dimension: usize) -> Result<usize> {
    dimension
        .checked_add(2)
        .ok_or_else(|| Error::InvalidInput("cohomology dimension metadata overflows".into()))
}

fn extend_dimensions(
    dimensions: &mut Vec<Vec<Vec<usize>>>,
    slots: usize,
    adjacency: &[Vec<usize>],
    limits: CohomologyLimits,
) -> Result<()> {
    let budget = limits.max_boundary_terms;
    let target = slots - 2;
    for dimension in 1..slots {
        let previous = &dimensions[dimension - 1];
        // A q-simplex costs q + 1 incidences. The bound on that layer
        // (or on vertices for q = 0) leaves the remainder for cofacets.
        let incidence_limit = if dimension == target {
            budget / (target + 1)
        } else if dimension == target + 1 {
            (budget - previous.len() * (target + 1)) / slots
        } else {
            usize::MAX
        };
        let next = extend_dimension(previous, adjacency, dimension, limits, incidence_limit)?;
        dimensions.push(next);
    }
    Ok(())
}

fn extend_dimension(
    simplices: &[Vec<usize>],
    adjacency: &[Vec<usize>],
    dimension: usize,
    limits: CohomologyLimits,
    incidence_limit: usize,
) -> Result<Vec<Vec<usize>>> {
    let simplex_limit = limits.max_simplices_per_dimension;
    let mut next = Vec::new();
    for simplex in simplices {
        let last = simplex.last().copied().unwrap_or(0);
        for &vertex in &adjacency[last] {
            if simplex[..simplex.len() - 1]
                .iter()
                .all(|&member| adjacency[member].binary_search(&vertex).is_ok())
            {
                if next.len() >= simplex_limit {
                    return Err(Error::InvalidInput(format!(
                        "dimension {dimension} cohomology simplex count exceeds the limit {simplex_limit}"
                    )));
                }
                if next.len() >= incidence_limit {
                    return Err(incidence_limit_error(limits.max_boundary_terms));
                }
                let mut cofacet = simplex.clone();
                cofacet.push(vertex);
                next.push(cofacet);
            }
        }
    }
    Ok(next)
}

pub(crate) fn space_from_complex(
    mut complex: ActiveComplex,
    vertex_count: usize,
    dimension: usize,
    scale: f64,
    modulus: u32,
    active_graph_digest: [u8; 32],
    limits: CohomologyLimits,
) -> Result<CohomologySpace> {
    check_incidence_budget(&complex, dimension, limits.max_boundary_terms)?;
    let modulus64 = u64::from(modulus);
    let q_simplices = complex.simplices(dimension);
    let coboundaries = reduced_coboundaries(&complex, dimension, modulus64)?;
    let basis_vectors = quotient_basis(
        q_simplices,
        complex.simplices(dimension + 1),
        &coboundaries,
        modulus64,
    )?;
    let simplex_counts = complex.dimensions.iter().map(Vec::len).collect::<Vec<_>>();
    let id = space_id(
        vertex_count,
        dimension,
        scale,
        modulus,
        &active_graph_digest,
        q_simplices,
        &basis_vectors,
    );
    let basis = canonical_classes(id, q_simplices, &basis_vectors);
    Ok(CohomologySpace {
        id,
        vertex_count,
        dimension,
        scale,
        modulus,
        active_graph_digest,
        simplex_counts,
        simplices: complex.dimensions.swap_remove(dimension),
        coboundaries,
        basis_vectors,
        basis,
    })
}

fn reduced_coboundaries(
    complex: &ActiveComplex,
    dimension: usize,
    modulus: u64,
) -> Result<Vec<SparseVector>> {
    if dimension == 0 {
        return Ok(Vec::new());
    }
    let generators = coboundary_image(
        &complex.dimensions[dimension - 1],
        &complex.dimensions[dimension],
        modulus,
    )?;
    Ok(rref(generators, modulus))
}

fn check_incidence_budget(
    complex: &ActiveComplex,
    dimension: usize,
    max_boundary_terms: usize,
) -> Result<()> {
    let cofacet_factor = checked_dimension_slots(dimension)?;
    let boundary_factor = cofacet_factor - 1;
    let incidence_count = complex.dimensions[dimension]
        .len()
        .checked_mul(boundary_factor)
        .and_then(|count| {
            complex.dimensions[dimension + 1]
                .len()
                .checked_mul(cofacet_factor)
                .and_then(|next| count.checked_add(next))
        })
        .ok_or_else(|| Error::InvalidInput("cohomology incidence count overflows".into()))?;
    if incidence_count > max_boundary_terms {
        return Err(incidence_limit_error(max_boundary_terms));
    }
    Ok(())
}

fn incidence_limit_error(max_boundary_terms: usize) -> Error {
    Error::InvalidInput(format!(
        "cohomology incidence count exceeds the limit {max_boundary_terms}"
    ))
}

fn quotient_basis(
    simplices: &[Vec<usize>],
    cofacets: &[Vec<usize>],
    coboundaries: &[SparseVector],
    modulus: u64,
) -> Result<Vec<SparseVector>> {
    // Each class has one cocycle that vanishes on the coboundary pivots.
    let mut pivots = coboundaries
        .iter()
        .map(|row| row.leading().expect("a reduced coboundary has a pivot").0)
        .peekable();
    let mut simplex_positions = Vec::with_capacity(simplices.len() - coboundaries.len());
    let mut face_variables = BTreeMap::new();
    for (position, simplex) in simplices.iter().enumerate() {
        let variable = if pivots.next_if_eq(&position).is_some() {
            None
        } else {
            let variable = simplex_positions.len();
            simplex_positions.push(position);
            Some(variable)
        };
        face_variables.insert(simplex.as_slice(), variable);
    }

    let equations = coboundary_equations(cofacets, &face_variables, modulus)?;
    drop(face_variables);
    let cocycles = nullspace(equations, simplex_positions.len(), modulus);
    Ok(rref(cocycles, modulus)
        .into_iter()
        .map(|row| {
            SparseVector(
                row.0
                    .into_iter()
                    .map(|(variable, coefficient)| (simplex_positions[variable], coefficient))
                    .collect(),
            )
        })
        .collect())
}

pub(super) fn canonical_classes(
    id: CohomologySpaceId,
    q_simplices: &[Vec<usize>],
    basis_vectors: &[SparseVector],
) -> Vec<CohomologyClass> {
    basis_vectors
        .iter()
        .enumerate()
        .map(|(basis_index, vector)| CohomologyClass {
            id: class_id(id, basis_index, vector),
            basis_index,
            terms: vector
                .0
                .iter()
                .map(|(&position, &coefficient)| CochainTerm {
                    simplex: q_simplices[position].clone(),
                    coefficient,
                })
                .collect(),
        })
        .collect()
}

fn coboundary_equations(
    cofacets: &[Vec<usize>],
    face_variables: &BTreeMap<&[usize], Option<usize>>,
    modulus: u64,
) -> Result<Vec<SparseVector>> {
    let mut face = Vec::new();
    cofacets
        .iter()
        .map(|cofacet| {
            let mut equation = SparseVector::default();
            for removed in 0..cofacet.len() {
                face.clear();
                face.extend_from_slice(&cofacet[..removed]);
                face.extend_from_slice(&cofacet[removed + 1..]);
                let variable = face_variables
                    .get(face.as_slice())
                    .copied()
                    .ok_or_else(|| {
                        Error::InvalidInput("cohomology coboundary omits a face".into())
                    })?;
                if let Some(variable) = variable {
                    equation.insert(variable, sign(removed, modulus));
                }
            }
            Ok(equation)
        })
        .collect()
}

fn coboundary_image(
    faces: &[Vec<usize>],
    simplices: &[Vec<usize>],
    modulus: u64,
) -> Result<Vec<SparseVector>> {
    let face_positions: BTreeMap<_, _> = faces
        .iter()
        .cloned()
        .enumerate()
        .map(|(position, simplex)| (simplex, position))
        .collect();
    let mut generators = vec![SparseVector::default(); faces.len()];
    for (simplex_position, simplex) in simplices.iter().enumerate() {
        for removed in 0..simplex.len() {
            let mut face = simplex.clone();
            face.remove(removed);
            let position = face_positions
                .get(&face)
                .copied()
                .ok_or_else(|| Error::InvalidInput("cohomology boundary omits a face".into()))?;
            generators[position].insert(simplex_position, sign(removed, modulus));
        }
    }
    Ok(generators)
}

pub(super) fn sign(position: usize, modulus: u64) -> u32 {
    if position % 2 == 0 {
        1
    } else {
        (modulus - 1) as u32
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn kernel_rejects_malformed_incidence() {
        let all_pivots = [SparseVector([(0, 1)].into())];
        assert!(quotient_basis(&[vec![0, 1]], &[vec![0, 1, 2]], &all_pivots, 5).is_err());
        let edges = [vec![0, 1], vec![0, 2], vec![1, 2]];
        assert!(quotient_basis(&edges, &[vec![0, 2, 1]], &[], 5).is_err());
    }
}
