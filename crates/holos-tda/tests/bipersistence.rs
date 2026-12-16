#![cfg(holos_repository_tests)]

use holos_tda::{
    Bigrade, BipersistenceArtifact, BipersistenceArtifactLimits, BipersistenceLimits,
    BipersistenceModule, BipersistenceRectangle, BipersistenceRegion, DegreeRipsBifiltration,
    DegreeRipsParams, SparseDistanceMatrix,
};
use holos_tda_check::{BipersistenceProofLimits, verify_bipersistence};
use sha2::{Digest, Sha256};

#[test]
fn every_unweighted_four_vertex_module_matches_the_dense_oracle() {
    for mask in 0u64..1 << 6 {
        check_graph(4, graph_from_binary_mask(4, mask));
    }
}

#[test]
#[ignore = "exhaustive 3^6 weighted graph sweep; run with --ignored in release"]
fn every_two_level_four_vertex_module_matches_the_dense_oracle() {
    for code in 0u64..3u64.pow(6) {
        check_graph(4, graph_from_ternary_code(4, code));
    }
}

fn check_graph(vertex_count: usize, edges: Vec<(usize, usize, f64)>) {
    let graph = SparseDistanceMatrix::from_triplets(vertex_count, &edges).unwrap();
    let degree_rips =
        DegreeRipsBifiltration::from_graph(&graph, DegreeRipsParams::default()).unwrap();
    let module =
        BipersistenceModule::from_degree_rips(&degree_rips, 2, BipersistenceLimits::default())
            .unwrap();
    for node in module.nodes() {
        let complex = direct_slice(
            vertex_count,
            &edges,
            module.scales()[node.grade.scale()],
            module.minimum_degrees()[node.grade.density()],
        );
        assert_eq!(node.rank, direct_h1_rank(vertex_count, &complex));
    }
    for lower_scale in 0..module.scales().len() {
        for lower_density in 0..module.minimum_degrees().len() {
            let lower_grade = Bigrade::new(lower_scale, lower_density);
            let lower = direct_slice(
                vertex_count,
                &edges,
                module.scales()[lower_scale],
                module.minimum_degrees()[lower_density],
            );
            for upper_scale in lower_scale..module.scales().len() {
                for upper_density in lower_density..module.minimum_degrees().len() {
                    let upper_grade = Bigrade::new(upper_scale, upper_density);
                    let upper = direct_slice(
                        vertex_count,
                        &edges,
                        module.scales()[upper_scale],
                        module.minimum_degrees()[upper_density],
                    );
                    assert_eq!(
                        module.map_rank(lower_grade, upper_grade).unwrap(),
                        direct_inclusion_rank(vertex_count, &lower, &upper),
                        "map {:?} to {:?} differs on {edges:?}",
                        lower_grade,
                        upper_grade,
                    );
                }
            }
        }
    }
}

#[test]
fn generalized_ranks_match_a_direct_limit_colimit_oracle() {
    let edges = vec![
        (0, 1, 1.0),
        (1, 2, 1.0),
        (2, 3, 1.0),
        (0, 3, 1.0),
        (0, 2, 2.0),
        (1, 3, 2.0),
    ];
    let graph = SparseDistanceMatrix::from_triplets(4, &edges).unwrap();
    let degree_rips =
        DegreeRipsBifiltration::from_graph(&graph, DegreeRipsParams::default()).unwrap();
    let module =
        BipersistenceModule::from_degree_rips(&degree_rips, 2, BipersistenceLimits::default())
            .unwrap();

    let mut checked_nontrivial = false;
    for lower_scale in 0..module.scales().len() {
        for lower_density in 0..module.minimum_degrees().len() {
            for upper_scale in lower_scale..module.scales().len() {
                for upper_density in lower_density..module.minimum_degrees().len() {
                    let lower = Bigrade::new(lower_scale, lower_density);
                    let upper = Bigrade::new(upper_scale, upper_density);
                    let rectangle =
                        holos_tda::bipersistence::BipersistenceRectangle::new(lower, upper)
                            .unwrap();
                    let expected = direct_rectangle_rank(
                        4,
                        &edges,
                        &module.scales()[lower_scale..=upper_scale],
                        &module.minimum_degrees()[lower_density..=upper_density],
                    );
                    assert_eq!(
                        module.rectangle_rank(rectangle).unwrap(),
                        expected,
                        "rectangle {:?} to {:?} differs",
                        lower,
                        upper,
                    );
                    if upper_scale > lower_scale && upper_density > lower_density {
                        checked_nontrivial = true;
                    }
                }
            }
        }
    }
    assert!(checked_nontrivial);
}

#[test]
fn connected_nonrectangular_region_matches_the_direct_oracle() {
    let edges = vec![
        (0, 1, 1.0),
        (1, 2, 1.0),
        (2, 3, 1.0),
        (0, 3, 1.0),
        (0, 2, 2.0),
        (1, 3, 2.0),
    ];
    let graph = SparseDistanceMatrix::from_triplets(4, &edges).unwrap();
    let degree_rips =
        DegreeRipsBifiltration::from_graph(&graph, DegreeRipsParams::default()).unwrap();
    let module =
        BipersistenceModule::from_degree_rips(&degree_rips, 2, BipersistenceLimits::default())
            .unwrap();
    let region = BipersistenceRegion::new(vec![
        Bigrade::new(0, 1),
        Bigrade::new(1, 0),
        Bigrade::new(1, 1),
        Bigrade::new(1, 2),
        Bigrade::new(2, 1),
    ])
    .unwrap();
    assert!(region.grades().windows(2).all(|pair| pair[0] != pair[1]));
    assert!(!region.grades().iter().any(|candidate| {
        region
            .grades()
            .iter()
            .all(|other| candidate.precedes(*other))
    }));
    assert!(!region.grades().iter().any(|candidate| {
        region
            .grades()
            .iter()
            .all(|other| other.precedes(*candidate))
    }));

    assert_eq!(
        module.region_rank(&region).unwrap(),
        direct_region_rank(
            4,
            &edges,
            module.scales(),
            module.minimum_degrees(),
            region.grades(),
        )
    );
}

#[test]
fn irregular_induced_covers_match_the_oracle_and_checker_at_the_exact_cap() {
    let edges = [
        (0, 1, 1.0),
        (1, 2, 1.0),
        (2, 3, 1.0),
        (0, 3, 1.0),
        (0, 4, 1.0),
        (2, 4, 1.0),
        (1, 5, 2.0),
        (3, 5, 2.0),
    ];
    // The region omits both grid intermediates between (0, 1) and (1, 2).
    // The six comparable pairs cost 8, 9, 9, 6, 6, and 12 terms in grade order.
    let grades = [(0, 1), (0, 3), (1, 0), (1, 2), (2, 2)];
    check_region_limits(&edges, &grades, &[2, 2, 1, 3, 3], 1, 50);
}

#[test]
fn equal_positive_ranks_can_have_a_smaller_region_rank() {
    let edges = [
        (0, 1, 1.0),
        (1, 2, 1.0),
        (2, 3, 1.0),
        (0, 3, 1.0),
        (0, 4, 1.0),
        (2, 4, 1.0),
        (1, 4, 2.0),
        (1, 5, 2.0),
        (3, 5, 2.0),
    ];
    // At scale two, (1, 4) fills one cycle and the path through vertex 5 adds one.
    // The identity costs eight terms and the rank-one restriction costs six.
    let grades = [(0, 1), (0, 3), (1, 2)];
    check_region_limits(&edges, &grades, &[2, 2, 2], 1, 14);
    // The two upper grades are incomparable. Each restricts to both lower grades.
    let grades = [(0, 1), (0, 2), (1, 3), (2, 2)];
    check_region_limits(&edges, &grades, &[2; 4], 1, 32);
}

#[test]
fn a_constant_rectangle_stops_before_the_last_cover_fills_the_loop() {
    let edges = [
        (0, 1, 1.0),
        (1, 2, 1.0),
        (2, 3, 1.0),
        (0, 3, 1.0),
        (0, 2, 1000.0),
    ];
    let graph = SparseDistanceMatrix::from_triplets(4, &edges).unwrap();
    let grid = DegreeRipsBifiltration::from_graph_on_grid(
        &graph,
        (1..=1000).map(f64::from).collect(),
        vec![0],
        DegreeRipsParams::default(),
    )
    .unwrap();
    let limits = BipersistenceArtifactLimits::default();
    let (mut artifact, module) = BipersistenceArtifact::build(&grid, 5, limits).unwrap();
    let rectangle = BipersistenceRectangle::new(Bigrade::new(0, 0), Bigrade::new(998, 0)).unwrap();
    assert_eq!(module.rectangle_rank(rectangle).unwrap(), 1);
    artifact
        .record_rectangle(&module, rectangle, limits)
        .unwrap();
    let bytes = artifact.encode(limits).unwrap();
    let mut proof = BipersistenceProofLimits::default();
    proof.max_linear_variables = 999;
    proof.max_linear_terms = 4 * 999 * 998 / 2;
    assert_eq!(verify_bipersistence(&bytes, proof).unwrap().rectangles, 1);
    proof.max_linear_terms -= 1;
    let error = verify_bipersistence(&bytes, proof).unwrap_err();
    assert!(
        error
            .to_string()
            .contains("coefficient count exceeds its limit")
    );
}

#[test]
fn zero_spaces_charge_only_the_nonzero_end_of_each_restriction() {
    let edges = [
        (0, 1, 1.0),
        (1, 2, 1.0),
        (2, 3, 1.0),
        (0, 3, 1.0),
        (0, 2, 2.0),
    ];
    let grades = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)];
    // One identity costs four terms. Seven comparable pairs have one zero end.
    check_region_limits(&edges, &grades, &[0, 1, 1, 0, 0, 0], 0, 11);
}

#[test]
fn a_zero_map_between_positive_ranks_still_charges_later_pairs() {
    let edges = [
        (0, 1, 1.0),
        (1, 2, 1.0),
        (2, 3, 1.0),
        (0, 3, 1.0),
        (0, 2, 2.0),
        (2, 4, 2.0),
        (4, 5, 2.0),
        (1, 5, 2.0),
    ];
    // The diagonal fills the first square. The new square restricts to zero.
    // The zero map costs two terms and the subsequent identity costs four.
    let grades = [(0, 2), (1, 1), (1, 3)];
    check_region_limits(&edges, &grades, &[1, 1, 1], 0, 6);
}

#[test]
fn generated_regions_match_the_oracle_at_the_exact_term_limit() {
    let edges = [
        (0, 1, 1.0),
        (1, 2, 1.0),
        (2, 3, 1.0),
        (0, 3, 1.0),
        (0, 4, 1.0),
        (2, 4, 1.0),
        (1, 5, 2.0),
        (3, 5, 2.0),
    ];
    let mut filled = edges.to_vec();
    filled.push((1, 4, 2.0));

    // Each of the two lower grades precedes both upper grades. Adding at most
    // two more grades bounds the oracle's direct sum at rank 17.
    let optional = [(0, 1), (0, 3), (1, 2), (2, 1), (2, 3)];
    for mask in (0u8..1 << optional.len()).filter(|mask| mask.count_ones() <= 2) {
        let mut grades = vec![(0, 2), (1, 1), (1, 3), (2, 2)];
        for (bit, grade) in optional.iter().enumerate() {
            if mask & (1 << bit) != 0 {
                grades.push(*grade);
            }
        }
        grades.sort_unstable();
        let [early, crossing, late] = comparable_pair_counts(&grades);

        // Each pair costs the sum of the ranks plus two terms per nonzero entry.
        // The path through vertex 5 adds a cycle. The edge (1, 4) fills an old
        // cycle and leaves one nonzero entry in each map across the change.
        let mut ranks = grades
            .iter()
            .map(|&(scale, _)| if scale == 0 { 2 } else { 3 })
            .collect::<Vec<_>>();
        let terms = 8 * early + 9 * crossing + 12 * late;
        check_region_limits(&edges, &grades, &ranks, 2, terms);
        ranks.fill(2);
        let terms = 8 * early + 6 * crossing + 8 * late;
        check_region_limits(&filled, &grades, &ranks, 1, terms);
    }
}

fn comparable_pair_counts(grades: &[(usize, usize)]) -> [usize; 3] {
    let mut counts = [0; 3];
    for (i, &(scale, density)) in grades.iter().enumerate() {
        for &(upper_scale, upper_density) in &grades[i + 1..] {
            if density <= upper_density {
                match (scale, upper_scale) {
                    (0, 0) => counts[0] += 1,
                    (0, _) => counts[1] += 1,
                    _ => counts[2] += 1,
                }
            }
        }
    }
    counts
}

fn check_region_limits(
    edges: &[(usize, usize, f64)],
    grades: &[(usize, usize)],
    ranks: &[usize],
    expected: usize,
    terms: usize,
) {
    let graph = SparseDistanceMatrix::from_triplets(6, edges).unwrap();
    let degree_rips = DegreeRipsBifiltration::from_graph_on_grid(
        &graph,
        vec![1.0, 2.0, 3.0],
        vec![3, 2, 1, 0],
        DegreeRipsParams::default(),
    )
    .unwrap();
    let region = BipersistenceRegion::new(
        grades
            .iter()
            .map(|&(scale, density)| Bigrade::new(scale, density))
            .collect(),
    )
    .unwrap();
    let binary =
        BipersistenceModule::from_degree_rips(&degree_rips, 2, BipersistenceLimits::default())
            .unwrap();
    let node_ranks = region
        .grades()
        .iter()
        .map(|&grade| binary.node(grade).unwrap().rank)
        .collect::<Vec<_>>();
    assert_eq!(node_ranks, ranks);
    assert_eq!(
        direct_region_rank(
            graph.len(),
            edges,
            binary.scales(),
            binary.minimum_degrees(),
            region.grades(),
        ),
        expected
    );
    assert_eq!(binary.region_rank(&region).unwrap(), expected);

    let encode = |limits| {
        let (mut artifact, module) =
            BipersistenceArtifact::build(&degree_rips, 47, limits).unwrap();
        assert_eq!(module.region_rank(&region).unwrap(), expected);
        artifact
            .record_region(&module, region.clone(), limits)
            .unwrap();
        artifact.encode(limits).unwrap()
    };
    let mut limits = BipersistenceArtifactLimits::default();
    let baseline = encode(limits);
    limits.module.max_linear_terms = terms;
    let bytes = encode(limits);
    assert_eq!(bytes, baseline);
    let mut proof = BipersistenceProofLimits::default();
    proof.max_linear_terms = terms;
    let checked = verify_bipersistence(&bytes, proof).unwrap();
    assert_eq!((checked.modulus, checked.regions), (47, 1));

    limits.module.max_linear_terms -= 1;
    let below = BipersistenceModule::from_degree_rips(&degree_rips, 47, limits.module).unwrap();
    assert!(
        below
            .region_rank(&region)
            .unwrap_err()
            .to_string()
            .contains("coefficient count exceeds the limit")
    );
    proof.max_linear_terms -= 1;
    assert!(
        verify_bipersistence(&bytes, proof)
            .unwrap_err()
            .to_string()
            .contains("coefficient count exceeds its limit")
    );
}

#[test]
fn checker_rejects_resealed_axis_and_map_tampering() {
    let bytes = artifact_bytes();
    let layout = artifact_layout(&bytes);
    let limits = BipersistenceProofLimits::default();

    let mut scale_tampered = bytes.clone();
    write_u64(
        &mut scale_tampered,
        layout.scale_start + 8,
        0.5f64.to_bits(),
    );
    reseal(&mut scale_tampered);
    let error = verify_bipersistence(&scale_tampered, limits)
        .unwrap_err()
        .to_string();
    assert!(
        error.contains("a bipersistence node differs from exact cohomology replay"),
        "{error}"
    );

    let mut density_tampered = bytes.clone();
    write_u64(&mut density_tampered, layout.density_start + 8, 3);
    reseal(&mut density_tampered);
    let error = verify_bipersistence(&density_tampered, limits)
        .unwrap_err()
        .to_string();
    assert!(
        error.contains("minimum degrees do not form a terminal descending axis"),
        "{error}"
    );

    let mut map_tampered = bytes;
    write_u64(&mut map_tampered, layout.first_map_rank, 1);
    reseal(&mut map_tampered);
    let error = verify_bipersistence(&map_tampered, limits)
        .unwrap_err()
        .to_string();
    assert!(
        error.contains("cover maps differ from exact restriction replay"),
        "{error}"
    );
}

fn artifact_bytes() -> Vec<u8> {
    let graph = SparseDistanceMatrix::from_triplets(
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
    .unwrap();
    let degree_rips =
        DegreeRipsBifiltration::from_graph(&graph, DegreeRipsParams::default()).unwrap();
    let (artifact, _) =
        BipersistenceArtifact::build(&degree_rips, 2, BipersistenceArtifactLimits::default())
            .unwrap();
    artifact
        .encode(BipersistenceArtifactLimits::default())
        .unwrap()
}

struct ArtifactLayout {
    scale_start: usize,
    density_start: usize,
    first_map_rank: usize,
}

fn artifact_layout(bytes: &[u8]) -> ArtifactLayout {
    let mut offset = 11;
    offset += 8;
    let edge_count = read_u64(bytes, offset) as usize;
    offset += 8 + edge_count * 24;
    offset += 8;
    offset += 4;
    let scale_count = read_u64(bytes, offset) as usize;
    offset += 8;
    let scale_start = offset;
    offset += scale_count * 8;
    let density_count = read_u64(bytes, offset) as usize;
    offset += 8;
    let density_start = offset;
    offset += density_count * 8;
    let node_count = read_u64(bytes, offset) as usize;
    offset += 8 + node_count * 56;
    let map_count = read_u64(bytes, offset);
    assert!(map_count > 0);
    offset += 8;
    let first_map_rank = offset + 16 + 16 + 32 + 32;
    ArtifactLayout {
        scale_start,
        density_start,
        first_map_rank,
    }
}

fn read_u64(bytes: &[u8], offset: usize) -> u64 {
    u64::from_be_bytes(bytes[offset..offset + 8].try_into().unwrap())
}

fn write_u64(bytes: &mut [u8], offset: usize, value: u64) {
    bytes[offset..offset + 8].copy_from_slice(&value.to_be_bytes());
}

fn reseal(bytes: &mut [u8]) {
    let split = bytes.len() - 32;
    let mut hash = Sha256::new();
    hash.update(b"holos-bipersistence-v2");
    hash.update(&bytes[..split]);
    let digest: [u8; 32] = hash.finalize().into();
    bytes[split..].copy_from_slice(&digest);
}

#[path = "bipersistence/oracle.rs"]
mod oracle;
use oracle::*;
