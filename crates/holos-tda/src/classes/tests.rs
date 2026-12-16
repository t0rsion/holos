use super::canonical::{canonical_space_basis, recanonicalize_space};
use super::*;

use crate::{RipsParams, SparseDistanceMatrix};

fn square() -> SparseDistanceMatrix {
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
fn square_class_is_closed_nontrivial_and_stable() {
    let matrix = square();
    let mut first = None;
    for modulus in [2, 3, 5] {
        for threads in [1, 3] {
            let params = RipsParams::new(1)
                .with_modulus(modulus)
                .with_threads(threads);
            let explained = rips_persistence_with_classes_sparse(&matrix, &params).unwrap();
            assert_eq!(explained.class_count(), 1);
            let class = explained.classes().next().unwrap();
            assert_eq!(class.interval.birth, 1.0);
            assert_eq!(class.interval.death, 2.0);
            validate_h1_cocycle(&matrix, &class.cocycle).unwrap();
            if modulus == 2 {
                match first {
                    None => first = Some(class.clone()),
                    Some(ref expected) => assert_eq!(class, expected),
                }
            }
        }
    }
}

#[test]
fn validator_rejects_a_triangle_defect_and_a_coboundary() {
    let triangle =
        SparseDistanceMatrix::from_triplets(3, &[(0, 1, 1.0), (0, 2, 1.0), (1, 2, 1.0)]).unwrap();
    let defect = Cocycle {
        modulus: 2,
        scale: 1.0,
        terms: vec![CocycleTerm {
            u: 0,
            v: 1,
            coefficient: 1,
        }],
    };
    assert!(
        validate_h1_cocycle(&triangle, &defect)
            .unwrap_err()
            .to_string()
            .contains("not closed")
    );

    let path = SparseDistanceMatrix::from_triplets(3, &[(0, 1, 1.0), (1, 2, 1.0)]).unwrap();
    let coboundary = Cocycle {
        modulus: 2,
        scale: 1.0,
        terms: vec![CocycleTerm {
            u: 0,
            v: 1,
            coefficient: 1,
        }],
    };
    assert!(
        validate_h1_cocycle(&path, &coboundary)
            .unwrap_err()
            .to_string()
            .contains("vertex coboundary")
    );
}

#[test]
fn random_graphs_return_one_valid_class_per_h1_interval() {
    let mut state = 0x17e2_a90c_4b65_d381u64;
    let mut next = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state
    };
    for case in 0..80 {
        let n = 5 + next() as usize % 9;
        let mut triplets = Vec::new();
        for u in 0..n {
            for v in u + 1..n {
                if next() % 5 < 2 {
                    triplets.push((u, v, (next() % 4) as f64));
                }
            }
        }
        let matrix = SparseDistanceMatrix::from_triplets(n, &triplets).unwrap();
        for modulus in [2, 3, 5] {
            let params = RipsParams::new(1).with_modulus(modulus).with_threshold(3.0);
            let explained = rips_persistence_with_classes_sparse(&matrix, &params)
                .unwrap_or_else(|error| panic!("case {case}, modulus {modulus}: {error}"));
            assert!(
                explained
                    .classes()
                    .map(|class| &class.interval)
                    .eq(explained.diagram.in_dim(1)),
                "case {case}, modulus {modulus}"
            );
            for space in &explained.spaces {
                let mut reference = space.clone();
                recanonicalize_space(&matrix, &mut reference).unwrap();
                assert_eq!(space, &reference, "case {case}, modulus {modulus}");
            }
            for class in explained.classes() {
                validate_h1_cocycle(&matrix, &class.cocycle).unwrap();
            }
        }
    }
}

#[test]
fn collapse_lifts_and_atlases_verify_on_random_graphs() {
    let mut state = 0x8c4f_172d_b365_e902u64;
    let mut next = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state
    };
    for case in 0..64 {
        let n = 5 + next() as usize % 5;
        let mut triplets = Vec::new();
        for u in 0..n {
            for v in u + 1..n {
                if next() % 5 < 3 {
                    triplets.push((u, v, (1 + next() % 4) as f64));
                }
            }
        }
        let matrix = SparseDistanceMatrix::from_triplets(n, &triplets).unwrap();
        for modulus in [2, 3] {
            let baseline = rips_persistence_with_classes_sparse(
                &matrix,
                &RipsParams::new(1).with_modulus(modulus),
            )
            .unwrap();
            let collapsed = crate::collapse::collapse_sparse(&matrix, None).unwrap();
            let mut reduced_params = RipsParams::new(1).with_modulus(modulus);
            reduced_params.threshold = Some(collapsed.certificate.terminal_level());
            let reduced =
                rips_persistence_with_classes_sparse(&collapsed.matrix, &reduced_params).unwrap();
            let explained = lift_h1_classes(&collapsed, reduced)
                .unwrap_or_else(|error| panic!("case {case}, modulus {modulus}: {error}"));
            assert_eq!(explained.diagram.bars, baseline.diagram.bars);
            for class in explained.classes() {
                validate_h1_cocycle(&matrix, &class.cocycle).unwrap();
            }
        }
    }
}

fn joined_squares() -> SparseDistanceMatrix {
    SparseDistanceMatrix::from_triplets(
        7,
        &[
            (0, 1, 1.0),
            (1, 2, 1.0),
            (2, 3, 1.0),
            (0, 3, 1.0),
            (0, 2, 2.0),
            (1, 3, 2.0),
            (3, 4, 1.0),
            (4, 5, 1.0),
            (5, 6, 1.0),
            (3, 6, 1.0),
            (3, 5, 2.0),
            (4, 6, 2.0),
        ],
    )
    .unwrap()
}

#[test]
fn an_interval_cannot_split_into_bases_at_adjacent_scales() {
    let matrix = joined_squares();
    let mut raw = Vec::new();
    let capture = crate::reduce::H1Capture {
        classes: Some(&mut raw),
        keep_pairs: false,
    };
    crate::solver::capture_h1(&matrix, &RipsParams::new(1), capture).unwrap();
    assert_eq!(raw.len(), 2);
    assert_eq!(raw[0].scale, raw[1].scale);
    raw[1].scale = f64::from_bits(raw[0].scale.to_bits() - 1);
    let error = canonical::canonical_spaces(&matrix, 2, raw).unwrap_err();
    assert!(error.to_string().contains("share a field and scale"));
}

#[test]
fn duplicate_intervals_form_one_class_space_with_a_canonical_basis() {
    let matrix = joined_squares();
    let serial = rips_persistence_with_classes_sparse(&matrix, &RipsParams::new(1)).unwrap();
    let parallel =
        rips_persistence_with_classes_sparse(&matrix, &RipsParams::new(1).with_threads(4)).unwrap();
    assert_eq!(serial.spaces, parallel.spaces);
    assert_eq!(serial.spaces.len(), 1);
    assert_eq!(serial.spaces[0].basis.len(), 2);
    let pairs = &serial.spaces[0].critical_pairs;
    assert_eq!(pairs.len(), 2);
    assert!(pairs[0].birth.vertices < pairs[1].birth.vertices);
    assert_eq!(serial.spaces[0].basis[0].group_id, serial.spaces[0].id);
    assert_eq!(serial.spaces[0].basis[1].group_id, serial.spaces[0].id);
    assert_ne!(serial.spaces[0].basis[0].id, serial.spaces[0].basis[1].id);
}

#[test]
fn lift_rejects_malformed_critical_pairs_on_finite_bars() {
    let collapsed = crate::collapse::collapse_sparse(&joined_squares(), None).unwrap();
    let explained =
        rips_persistence_with_classes_sparse(&collapsed.matrix, &RipsParams::new(1)).unwrap();
    let pairs = &explained.spaces[0].critical_pairs;
    let rejects = |death| {
        let mut bad = explained.clone();
        bad.spaces[0].critical_pairs[0].death = death;
        assert!(lift_h1_classes(&collapsed, bad).is_err());
    };
    rejects(None);
    rejects(pairs[1].death.clone());
    let death = pairs[0].death.as_ref().unwrap();
    for vertices in [vec![0, 1], vec![2, 1, 0], vec![0, 1, 6], vec![0, 1, 7]] {
        let mut triangle = death.clone();
        triangle.vertices = vertices;
        rejects(Some(triangle));
    }
    let mut triangle = death.clone();
    triangle.value = 3.0;
    rejects(Some(triangle));
    let (u, v, _) = collapsed
        .matrix
        .edges()
        .find(|&(_, _, value)| value == death.value)
        .unwrap();
    let mut bad = explained.clone();
    bad.spaces[0].critical_pairs[0].birth.vertices = vec![u, v];
    assert!(lift_h1_classes(&collapsed, bad).is_err());
}

#[test]
fn class_space_basis_is_canonical_for_any_seed_order() {
    let matrix = SparseDistanceMatrix::from_triplets(
        8,
        &[
            (0, 1, 1.0),
            (0, 3, 1.0),
            (1, 2, 1.0),
            (2, 3, 1.0),
            (4, 5, 1.0),
            (4, 7, 1.0),
            (5, 6, 1.0),
            (6, 7, 1.0),
        ],
    )
    .unwrap();
    let cocycle = |terms| Cocycle {
        modulus: 2,
        scale: 1.0,
        terms,
    };
    let first = CocycleTerm {
        u: 2,
        v: 3,
        coefficient: 1,
    };
    let second = CocycleTerm {
        u: 6,
        v: 7,
        coefficient: 1,
    };
    let seeds = [cocycle(vec![second]), cocycle(vec![first, second])];
    let expected = vec![cocycle(vec![first]), cocycle(vec![second])];
    let basis = canonical_space_basis(&matrix, 2, &seeds).unwrap();
    assert_eq!(basis, expected);
    assert_eq!(canonical_space_basis(&matrix, 2, &basis).unwrap(), basis);
}

#[test]
fn edge_collapse_lifts_classes_to_the_original_graph() {
    let matrix = square();
    for modulus in [2, 3, 5] {
        let baseline = rips_persistence_with_classes_sparse(
            &matrix,
            &RipsParams::new(1).with_modulus(modulus),
        )
        .unwrap();
        let params = RipsParams::new(1)
            .with_modulus(modulus)
            .with_threads(3)
            .with_edge_collapse();
        let explained = rips_persistence_with_classes_sparse(&matrix, &params)
            .unwrap_or_else(|error| panic!("modulus {modulus}: {error}"));
        assert_eq!(explained.diagram.bars, baseline.diagram.bars);
        assert_eq!(explained.class_count(), 1);
        validate_h1_cocycle(&matrix, &explained.classes().next().unwrap().cocycle).unwrap();
        assert_eq!(explained.spaces, baseline.spaces, "modulus {modulus}");
    }
}

#[test]
fn collapse_lift_rejects_classes_from_another_graph() {
    let params = RipsParams::new(1).with_threshold(1.0);
    let collapsed = crate::collapse::collapse_sparse(&square(), params.threshold).unwrap();
    let other = SparseDistanceMatrix::from_triplets(
        4,
        &[(0, 1, 0.5), (1, 2, 1.0), (2, 3, 1.0), (0, 3, 1.0)],
    )
    .unwrap();
    let explained = rips_persistence_with_classes_sparse(&other, &params).unwrap();
    let class = explained.classes().next().unwrap();
    validate_h1_cocycle(&collapsed.matrix, &class.cocycle).unwrap();

    let error = lift_h1_classes(&collapsed, explained).unwrap_err();
    assert!(error.to_string().contains("different active graph"));
}

#[test]
fn collapse_lift_rejects_an_invalid_field() {
    let params = RipsParams::new(1).with_threshold(1.0);
    let collapsed = crate::collapse::collapse_sparse(&square(), params.threshold).unwrap();
    let mut explained = rips_persistence_with_classes_sparse(&collapsed.matrix, &params).unwrap();
    explained.spaces[0].basis[0].cocycle.modulus = 0;

    let error = lift_h1_classes(&collapsed, explained).unwrap_err();
    assert!(error.to_string().contains("modulus must be a prime"));
}

#[test]
fn scalar_classes_carry_interval_bound_provenance() {
    let matrix = square();
    let explained =
        rips_persistence_with_classes_sparse(&matrix, &RipsParams::new(1).with_modulus(3)).unwrap();
    let class = explained.classes().next().unwrap();
    let provenance = class.provenance().unwrap();
    assert_eq!(provenance.interval(), class.interval);
    assert_eq!(provenance.modulus(), class.cocycle.modulus);
    assert_eq!(provenance.scale().to_bits(), class.cocycle.scale.to_bits());
    assert_eq!(provenance.class_digest(), class.id.as_bytes());
    class.validate_provenance(&matrix).unwrap();

    let changed = SparseDistanceMatrix::from_triplets(
        4,
        &[
            (0, 1, 1.1),
            (1, 2, 1.0),
            (2, 3, 1.0),
            (0, 3, 1.0),
            (0, 2, 2.0),
            (1, 3, 2.0),
        ],
    )
    .unwrap();
    let error = class.validate_provenance(&changed).unwrap_err();
    assert!(error.to_string().contains("different active graph"));

    let mut altered = class.clone();
    altered.interval.birth = 0.5;
    let error = altered.validate_provenance(&matrix).unwrap_err();
    assert!(error.to_string().contains("differs from its provenance"));

    let mut altered = class.clone();
    let mut class_digest = *altered.id.as_bytes();
    class_digest[0] ^= 1;
    altered.id = BasisClassId::from_bytes(class_digest);
    let error = altered.validate_provenance(&matrix).unwrap_err();
    assert!(error.to_string().contains("identity differs"));

    let mut altered = class.clone();
    altered.cocycle.terms.push(CocycleTerm {
        u: 1,
        v: 2,
        coefficient: 1,
    });
    let error = altered.validate_provenance(&matrix).unwrap_err();
    assert!(error.to_string().contains("identifier is not canonical"));
}

#[test]
fn negative_zero_threshold_gives_canonical_essential_classes() {
    let distances = vec![0.0, 1.0, 0.0, 0.0, f64::INFINITY, 0.0];
    let dense = crate::DistanceMatrix::from_condensed(distances).unwrap();
    let sparse = dense.to_sparse_at(f64::INFINITY).unwrap();
    let positive = RipsParams::new(1).with_threshold(0.0);
    let expected = rips_persistence_with_classes_sparse(&sparse, &positive).unwrap();
    let check = |explained: ExplainedDiagram| {
        let class = explained.classes().next().unwrap();
        assert!(class.interval.is_essential());
        class.validate_provenance(&sparse).unwrap();
        assert_eq!(class.cocycle.scale.to_bits(), 0.0f64.to_bits());
        assert_eq!(explained.spaces, expected.spaces);
    };

    let params = positive.with_threshold(-0.0);
    check(rips_persistence_with_classes_sparse(&sparse, &params).unwrap());
    check(
        crate::rips_cycles_with_classes_sparse(&sparse, &params)
            .unwrap()
            .0,
    );
    check(crate::rips_persistence_with_classes(&dense, &params).unwrap());
    check(crate::rips_cycles_with_classes(&dense, &params).unwrap().0);
    let collapsed = params.with_edge_collapse();
    check(rips_persistence_with_classes_sparse(&sparse, &collapsed).unwrap());
    check(crate::rips_persistence_with_classes(&dense, &collapsed).unwrap());
}

#[test]
fn provenance_rejects_noncanonical_interval_deaths() {
    let matrix = square();
    let explained =
        rips_persistence_with_classes_sparse(&matrix, &RipsParams::new(1).with_modulus(3)).unwrap();
    let class = explained.classes().next().unwrap();
    for death in [f64::NEG_INFINITY, f64::NAN] {
        let mut altered = class.clone();
        altered.interval.death = death;
        let (source_graph_digest, class_digest, modulus, scale) = {
            let provenance = altered.provenance.as_ref().unwrap();
            (
                *provenance.source_graph_digest(),
                *provenance.class_digest(),
                provenance.modulus(),
                provenance.scale(),
            )
        };
        altered.provenance = Some(PersistentClassProvenance::from_parts(
            source_graph_digest,
            class_digest,
            altered.interval,
            modulus,
            scale,
        ));
        let error = altered.validate_provenance(&matrix).unwrap_err();
        assert!(
            error
                .to_string()
                .contains("representative is outside its interval"),
            "death {death:?}: {error}"
        );
    }
}

#[test]
fn sparse_cocycle_errors_name_the_first_defective_triangle() {
    let mut edges = vec![
        (0, 1, 1.0),
        (0, 4, 1.0),
        (1, 4, 1.0),
        (0, 2, 1.0),
        (0, 3, 1.0),
        (2, 3, 1.0),
    ];
    let cocycle = Cocycle {
        modulus: 5,
        scale: 1.0,
        terms: vec![
            CocycleTerm {
                u: 0,
                v: 1,
                coefficient: 1,
            },
            CocycleTerm {
                u: 2,
                v: 3,
                coefficient: 3,
            },
        ],
    };
    for n in [5, 40] {
        edges.extend((5..n).map(|leaf| (1, leaf, 1.0)));
        let graph = SparseDistanceMatrix::from_triplets(n, &edges).unwrap();
        let error = validate_h1_cocycle(&graph, &cocycle).unwrap_err();
        assert!(error.to_string().contains("triangle (0, 1, 4)"), "{error}");
    }
}
