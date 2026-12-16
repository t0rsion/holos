use super::*;

#[test]
fn affine_solution_uses_free_columns_in_ascending_order() {
    let columns = [
        SparseVector([(1, 1)].into()),
        SparseVector([(1, 2)].into()),
        SparseVector::default(),
        SparseVector([(0, 1), (1, 1)].into()),
        SparseVector([(0, 2), (1, 1)].into()),
    ];
    let target = SparseVector([(0, 4), (1, 1)].into());
    let (particular, kernel) = affine_solution(&columns, &target, 2, 5).unwrap();
    assert_eq!(particular.0, [(0, 2), (3, 4)].into());
    assert_eq!(
        kernel.into_iter().map(|row| row.0).collect::<Vec<_>>(),
        vec![
            [(0, 3), (1, 1)].into(),
            [(2, 1)].into(),
            [(0, 1), (3, 3), (4, 1)].into(),
        ],
    );
}

#[test]
fn a_nonzero_target_outside_the_image_has_no_solution() {
    let target = SparseVector([(2, 4)].into());
    assert!(affine_solution(&[], &target, 3, 5).is_none());
}
