#![cfg(holos_repository_tests)]

use holos_tda::{
    Bigrade, BipersistenceArtifact, BipersistenceArtifactLimits, BipersistenceRectangle,
    CircularCoordinateArtifact, DegreeRipsBifiltration, DegreeRipsParams, RipsParams,
    SparseDistanceMatrix, circular_coordinate_for_class, rips_persistence_with_classes_sparse,
};
use holos_tda_check::{
    BipersistenceProofLimits, CircularProofLimits, verify_bipersistence, verify_circular_coordinate,
};

fn cycle_with_isolated_vertex(edge: f64) -> SparseDistanceMatrix {
    SparseDistanceMatrix::from_triplets(5, &[(0, 1, edge), (1, 2, 1.0), (2, 3, 1.0), (0, 3, 1.0)])
        .unwrap()
}

fn weighted_square() -> SparseDistanceMatrix {
    SparseDistanceMatrix::from_triplets(
        4,
        &[
            (0, 1, 1.0),
            (1, 2, 1.0),
            (2, 3, 1.0),
            (0, 3, 1.0),
            (0, 2, 2.0),
            (1, 3, 2.0),
        ],
    )
    .unwrap()
}

#[test]
fn circular_bytes_cross_the_independent_checker_boundary() {
    let graph = cycle_with_isolated_vertex(1.0);
    let explained =
        rips_persistence_with_classes_sparse(&graph, &RipsParams::new(1).with_modulus(47)).unwrap();
    let coordinate = circular_coordinate_for_class(
        &graph,
        explained.classes().next().unwrap(),
        Default::default(),
    )
    .unwrap();
    let bytes = CircularCoordinateArtifact::from_coordinate(&graph, &coordinate)
        .unwrap()
        .encode()
        .unwrap();

    let checked = verify_circular_coordinate(&bytes, CircularProofLimits::default()).unwrap();
    assert_eq!(checked.coordinates, 1);
    assert_eq!(checked.states, 1);
    assert_eq!(checked.modulus, 47);
}

#[test]
fn bipersistence_bytes_cross_the_independent_checker_boundary() {
    let graph = weighted_square();
    let degree_rips =
        DegreeRipsBifiltration::from_graph(&graph, DegreeRipsParams::default()).unwrap();
    let limits = BipersistenceArtifactLimits::default();
    let (mut artifact, module) = BipersistenceArtifact::build(&degree_rips, 47, limits).unwrap();
    artifact
        .record_rectangle(
            &module,
            BipersistenceRectangle::new(Bigrade::new(1, 1), Bigrade::new(2, 3)).unwrap(),
            limits,
        )
        .unwrap();
    let bytes = artifact.encode(limits).unwrap();

    let checked = verify_bipersistence(&bytes, BipersistenceProofLimits::default()).unwrap();
    assert_eq!(checked.vertices, graph.len());
    assert_eq!(checked.nodes, module.nodes().len());
    assert_eq!(checked.rectangles, 1);
}
