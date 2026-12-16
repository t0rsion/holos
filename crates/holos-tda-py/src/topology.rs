//! Fixed-scale cohomology bindings.

use pyo3::prelude::*;

use super::common::*;

#[pyfunction]
#[pyo3(signature = (n, triplets, num_triplets, dimension, scale, modulus=2))]
pub(crate) fn fixed_cohomology(
    py: Python<'_>,
    n: usize,
    triplets: &[u8],
    num_triplets: usize,
    dimension: usize,
    scale: f64,
    modulus: u32,
) -> PyResult<FixedCohomologyRecord> {
    py.detach(|| {
        let graph = sparse_graph(n, triplets, num_triplets).map_err(to_err)?;
        let space = cohomology_space(
            &graph,
            dimension,
            scale,
            modulus,
            CohomologyLimits::default(),
        )
        .map_err(to_err)?;
        Ok((
            space.id().to_string(),
            space.simplex_counts().to_vec(),
            space
                .basis()
                .iter()
                .map(|class| {
                    (
                        class.id.to_string(),
                        class
                            .terms
                            .iter()
                            .map(|term| (term.simplex.clone(), term.coefficient))
                            .collect(),
                    )
                })
                .collect(),
        ))
    })
}

#[pyfunction]
#[pyo3(signature = (n, old_triplets, num_old_triplets, new_triplets, num_new_triplets, dimension, scale, modulus=2))]
#[allow(clippy::too_many_arguments)]
pub(crate) fn relate_fixed_cohomology(
    py: Python<'_>,
    n: usize,
    old_triplets: &[u8],
    num_old_triplets: usize,
    new_triplets: &[u8],
    num_new_triplets: usize,
    dimension: usize,
    scale: f64,
    modulus: u32,
) -> PyResult<CohomologyRelationRecord> {
    py.detach(|| {
        let old_triplets = decode_triplets(old_triplets, num_old_triplets).map_err(to_err)?;
        let new_triplets = decode_triplets(new_triplets, num_new_triplets).map_err(to_err)?;
        let old_graph = SparseDistanceMatrix::from_triplet_iter(n, old_triplets).map_err(to_err)?;
        let new_graph = SparseDistanceMatrix::from_triplet_iter(n, new_triplets).map_err(to_err)?;
        let limits = CohomologyLimits::default();
        let old =
            cohomology_space(&old_graph, dimension, scale, modulus, limits).map_err(to_err)?;
        let new =
            cohomology_space(&new_graph, dimension, scale, modulus, limits).map_err(to_err)?;
        let relation =
            cohomology_relation(&old_graph, &old, &new_graph, &new, limits).map_err(to_err)?;
        let basis = relation
            .basis()
            .iter()
            .map(|vector| {
                (
                    vector
                        .old
                        .iter()
                        .map(|term| (term.class.to_string(), term.coefficient))
                        .collect(),
                    vector
                        .new
                        .iter()
                        .map(|term| (term.class.to_string(), term.coefficient))
                        .collect(),
                )
            })
            .collect();
        Ok((
            relation.old_rank(),
            relation.new_rank(),
            relation.old_image_rank(),
            relation.new_image_rank(),
            relation.old_kernel_rank(),
            relation.new_kernel_rank(),
            relation.relation_rank(),
            relation.is_isomorphism(),
            basis,
        ))
    })
}
