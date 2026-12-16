use super::api::cohomology_space;
use super::complex::{ActiveComplex, canonical_classes, sign};
use super::digest::{active_graph_digest, space_id};
use super::model::CohomologyLimits;
use crate::SparseDistanceMatrix;
use crate::linear::{SparseVector, nullspace, reduce_by_basis, rref};

pub(super) fn assert_matches_reference(
    graph: &SparseDistanceMatrix,
    dimension: usize,
    scale: f64,
    modulus: u32,
) {
    let limits = CohomologyLimits::default();
    let active_edges = graph
        .edges()
        .filter(|&(_, _, value)| value <= scale)
        .map(|(u, v, _)| (u, v));
    let complex = ActiveComplex::build(graph.len(), dimension, active_edges, limits).unwrap();
    let field = u64::from(modulus);
    let (simplices, coboundaries) = complex
        .restriction_data(dimension, field, limits.max_boundary_terms)
        .unwrap();
    let cofacets = complex.simplices(dimension + 1);
    let reference = projected_basis(
        unrestricted_cocycles(simplices, cofacets, field),
        &coboundaries,
        field,
    );
    let id = space_id(
        graph.len(),
        dimension,
        scale,
        modulus,
        &active_graph_digest(graph, scale),
        simplices,
        &reference,
    );
    let simplex_counts: Vec<_> = (0..=dimension + 1)
        .map(|dimension| complex.simplices(dimension).len())
        .collect();
    let actual = cohomology_space(graph, dimension, scale, modulus, limits).unwrap();

    assert_eq!(actual.basis_vectors, reference);
    assert_eq!(actual.coboundaries, coboundaries);
    assert_eq!(actual.simplices.as_slice(), simplices);
    assert_eq!(actual.simplex_counts, simplex_counts);
    assert_eq!(actual.id, id);
    assert_eq!(actual.basis, canonical_classes(id, simplices, &reference));
}

fn unrestricted_cocycles(
    simplices: &[Vec<usize>],
    cofacets: &[Vec<usize>],
    modulus: u64,
) -> Vec<SparseVector> {
    let equations = cofacets
        .iter()
        .map(|cofacet| {
            let terms = (0..cofacet.len()).map(|removed| {
                let mut face = cofacet.clone();
                face.remove(removed);
                let position = simplices.binary_search(&face).unwrap();
                (position, sign(removed, modulus))
            });
            SparseVector(terms.collect())
        })
        .collect();
    nullspace(equations, simplices.len(), modulus)
}

fn projected_basis(
    mut cocycles: Vec<SparseVector>,
    coboundaries: &[SparseVector],
    modulus: u64,
) -> Vec<SparseVector> {
    for cocycle in &mut cocycles {
        reduce_by_basis(cocycle, coboundaries, modulus);
    }
    rref(cocycles, modulus)
}

fn graph_from_mask(vertex_count: usize, mask: u64, weight: f64) -> SparseDistanceMatrix {
    let mut bit = 0;
    let mut edges = Vec::new();
    for u in 0..vertex_count {
        for v in (u + 1)..vertex_count {
            if mask & (1 << bit) != 0 {
                edges.push((u, v, weight));
            }
            bit += 1;
        }
    }
    SparseDistanceMatrix::from_triplets(vertex_count, &edges).unwrap()
}

#[test]
fn reduced_kernel_matches_reference_on_all_small_graphs() {
    for vertex_count in 0usize..=5 {
        let pair_count = vertex_count * vertex_count.saturating_sub(1) / 2;
        for mask in 0..(1u64 << pair_count) {
            let graph = graph_from_mask(vertex_count, mask, 1.0);
            for modulus in [2, 3, 5] {
                assert_matches_reference(&graph, 1, 1.0, modulus);
            }
        }
    }
}

fn weighted_fixture() -> SparseDistanceMatrix {
    SparseDistanceMatrix::from_triplets(
        9,
        &[
            (0, 1, 0.0),
            (1, 2, 1.0),
            (2, 3, 1.0),
            (0, 3, 2.0),
            (0, 2, 1.0),
            (3, 4, 0.0),
            (4, 5, 1.0),
            (5, 6, 1.0),
            (3, 6, 2.0),
            (4, 6, 1.0),
            (6, 7, 0.0),
            (7, 8, 0.0),
        ],
    )
    .unwrap()
}

#[test]
fn reduced_kernel_matches_at_weight_ties_and_zero_scales() {
    let graph = weighted_fixture();
    for scale in [-0.0, 0.0, 1.0, 2.0] {
        for modulus in [2, 3, 5] {
            assert_matches_reference(&graph, 0, scale, modulus);
            assert_matches_reference(&graph, 1, scale, modulus);
        }
    }
}

fn larger_fixture() -> SparseDistanceMatrix {
    let vertex_count = 36;
    let edges = (0..vertex_count)
        .flat_map(|u| ((u + 1)..vertex_count).map(move |v| (u, v)))
        .filter(|&(u, v)| {
            v == u + 1
                || (v == u + 5 && u % 2 == 0)
                || (v == u + 7 && u % 3 == 0)
                || (u * 11 + v * 7) % 29 == 0
        })
        .map(|(u, v)| (u, v, 1.0))
        .collect::<Vec<_>>();
    SparseDistanceMatrix::from_triplets(vertex_count, &edges).unwrap()
}

#[test]
fn reduced_kernel_matches_on_larger_sparse_and_triangle_fixture() {
    let graph = larger_fixture();
    for modulus in [2, 3, 5] {
        assert_matches_reference(&graph, 1, 1.0, modulus);
    }
}

#[test]
fn maximal_dimension_is_checked_before_simplex_loop() {
    let graph = SparseDistanceMatrix::from_triplets(1, &[]).unwrap();
    let limits = CohomologyLimits {
        max_dimension: usize::MAX,
        ..CohomologyLimits::default()
    };

    assert!(cohomology_space(&graph, usize::MAX, 0.0, 2, limits).is_err());
    assert!(cohomology_space(&graph, usize::MAX - 1, 0.0, 2, limits).is_err());
    assert!(cohomology_space(&graph, 0, 0.0, 2, limits).is_ok());
}

#[test]
fn active_complex_rejects_vertex_incidence_over_budget() {
    let limits = CohomologyLimits {
        max_boundary_terms: 4,
        ..CohomologyLimits::default()
    };
    let result = ActiveComplex::build(5, 0, std::iter::empty(), limits);

    assert!(matches!(
        result,
        Err(crate::Error::InvalidInput(message))
            if message == "cohomology incidence count exceeds the limit 4"
    ));
}

#[test]
fn active_complex_rejects_cofacet_incidence_over_budget() {
    let edges = (0..4).flat_map(|u| ((u + 1)..4).map(move |v| (u, v)));
    let limits = CohomologyLimits {
        max_boundary_terms: 23,
        ..CohomologyLimits::default()
    };
    let result = ActiveComplex::build(4, 1, edges, limits);

    assert!(matches!(
        result,
        Err(crate::Error::InvalidInput(message))
            if message == "cohomology incidence count exceeds the limit 23"
    ));
}

#[test]
fn active_complex_accepts_cofacet_incidence_at_budget() {
    let edges = (0..4).flat_map(|u| ((u + 1)..4).map(move |v| (u, v)));
    let limits = CohomologyLimits {
        max_boundary_terms: 24,
        ..CohomologyLimits::default()
    };
    let result = ActiveComplex::build(4, 1, edges, limits)
        .and_then(|complex| complex.restriction_data(1, 5, 24).map(|_| ()));

    assert!(result.is_ok());
}
