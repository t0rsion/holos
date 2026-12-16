use super::*;

fn definition(grades: &[Bigrade]) -> Vec<(usize, usize)> {
    let mut covers = Vec::new();
    for (lower, &source) in grades.iter().enumerate() {
        for (upper, &target) in grades.iter().enumerate().skip(lower + 1) {
            let intermediate = grades[lower + 1..upper]
                .iter()
                .any(|&grade| source.precedes(grade) && grade.precedes(target));
            if source.precedes(target) && !intermediate {
                covers.push((lower, upper));
            }
        }
    }
    covers
}

fn check_induced_covers(grades: &[Bigrade]) {
    let expected = definition(grades);
    let mut sweep = Vec::new();
    let result = visit_induced_covers(grades, |lower, upper| {
        sweep.push((lower, upper));
        Ok(ControlFlow::Continue(()))
    })
    .unwrap();
    assert_eq!(result, ControlFlow::Continue(()));
    sweep.sort_unstable();
    assert_eq!(sweep, expected, "{grades:?}");
}

#[test]
fn induced_covers_match_the_definition_for_all_three_by_three_subsets() {
    let grid = (0..3)
        .flat_map(|scale| (0..3).map(move |density| Bigrade::new(scale, density)))
        .collect::<Vec<_>>();
    for mask in 0..(1u16 << grid.len()) {
        let grades = grid
            .iter()
            .enumerate()
            .filter_map(|(position, &grade)| (mask & (1u16 << position) != 0).then_some(grade))
            .collect::<Vec<_>>();
        check_induced_covers(&grades);
    }
}

#[test]
fn every_pair_between_two_comparable_antichains_is_a_cover() {
    let grades = [(0, 2), (1, 1), (2, 0), (3, 5), (4, 4), (5, 3)]
        .map(|(scale, density)| Bigrade::new(scale, density));
    assert_eq!(definition(&grades).len(), 9);
    check_induced_covers(&grades);
}

#[test]
fn exact_replay_charges_the_source_rank_first() {
    let mut limits = BipersistenceLimits {
        max_linear_terms: usize::MAX - 2,
        ..BipersistenceLimits::default()
    };
    let terms = usize::MAX - 2;
    assert!(
        RegionMap::Zero
            .charge(terms, 1, 3, limits)
            .unwrap_err()
            .to_string()
            .contains("coefficient count exceeds the limit")
    );
    limits.max_linear_terms += 1;
    assert!(
        RegionMap::Zero
            .charge(terms, 1, 3, limits)
            .unwrap_err()
            .to_string()
            .contains("coefficient count overflows")
    );
}

#[test]
fn exact_replay_checks_columns_separately_in_basis_order() {
    let mut limits = BipersistenceLimits {
        max_linear_terms: usize::MAX - 2,
        ..BipersistenceLimits::default()
    };
    let terms = usize::MAX - 7;
    let map = RegionMap::Composed(LinearMap {
        target_rank: 2,
        columns: vec![
            SparseVector(BTreeMap::from([(0, 1)])),
            SparseVector(BTreeMap::from([(0, 1), (1, 1)])),
        ],
    });
    assert!(
        map.charge(terms, 2, 2, limits)
            .unwrap_err()
            .to_string()
            .contains("coefficient count exceeds the limit")
    );
    limits.max_linear_terms += 1;
    assert!(
        map.charge(terms, 2, 2, limits)
            .unwrap_err()
            .to_string()
            .contains("coefficient count overflows")
    );
}

#[test]
fn exact_replay_visits_charged_pairs_in_grade_order() {
    let grades = [(0, 0), (0, 2), (1, 0), (1, 1), (2, 2)]
        .map(|(scale, density)| Bigrade::new(scale, density));
    let mut pairs = Vec::new();
    visit_charged_pairs(&grades, &[0, 1, 2, 0, 1], |lower, upper| {
        pairs.push((lower, upper));
        Ok(())
    })
    .unwrap();
    assert_eq!(
        pairs,
        [(0, 1), (0, 2), (0, 4), (1, 4), (2, 3), (2, 4), (3, 4)]
    );
}
