use std::collections::BTreeMap;

use super::{SparseColumn, reduce_with_basis};
use crate::certificate::{CertificateLimits, ChangeColumn, ReductionCertificate};
use crate::{RipsParams, SparseDistanceMatrix};

fn column(rows: &[(usize, u64)]) -> SparseColumn {
    let mut result = SparseColumn::with_capacity(rows.len());
    for &(row, value) in rows {
        result.insert(row, value);
    }
    result
}

#[test]
fn insertion_replaces_nonzero_rows_and_ignores_zeros() {
    let result = column(&[
        (usize::MAX, 4),
        (1, 1),
        (0, 0),
        (3, 1),
        (1, 2),
        (usize::MAX, 0),
    ]);
    assert_eq!(result.pivot(), Some((usize::MAX, 4)));
    assert_eq!(
        result.iter().collect::<Vec<_>>(),
        [(1, 2), (3, 1), (usize::MAX, 4)]
    );
}

fn rows(mask: u32, modulus: u64) -> Vec<(usize, u64)> {
    (0..5)
        .rev()
        .filter(|&i| mask & (1 << i) != 0)
        .map(|i| (i, modulus - 1 - i as u64 % (modulus - 1)))
        .collect()
}

fn check_sum(left: &[(usize, u64)], right: &[(usize, u64)], factor: u64, modulus: u64) {
    let mut expected = left.iter().copied().collect::<BTreeMap<_, _>>();
    for &(index, value) in right {
        let old = expected.get(&index).copied().unwrap_or_default();
        let sum = u128::from(old) + u128::from(factor) * u128::from(value);
        let next = (sum % u128::from(modulus)) as u64;
        if next == 0 {
            expected.remove(&index);
        } else {
            expected.insert(index, next);
        }
    }
    let expected: Vec<_> = expected.into_iter().collect();
    let mut target = column(left);
    target.add_scaled(&column(right), factor, modulus);
    assert_eq!(target.pivot(), expected.last().copied());
    assert_eq!(target.iter().len(), expected.len());
    assert_eq!(target.iter().collect::<Vec<_>>(), expected);
}

#[test]
fn scaled_addition_matches_the_map_for_all_five_row_supports() {
    for modulus in [2, 5, 32749] {
        for left in 0..32 {
            for right in 0..32 {
                for factor in [0, 1, 2 % modulus, modulus - 1] {
                    check_sum(&rows(left, modulus), &rows(right, modulus), factor, modulus);
                }
            }
        }
    }
}

#[test]
fn merge_preserves_the_prefix_and_suffix_around_cancelled_rows() {
    check_sum(
        &[(0, 1), (3, 4), (7, 3), (8, 4), (10, 2), (usize::MAX, 1)],
        &[(2, 1), (3, 3), (5, 1), (7, 1), (10, 4)],
        2,
        5,
    );
}

fn terms(column: &ChangeColumn) -> Vec<(usize, u32)> {
    column
        .terms
        .iter()
        .map(|t| (t.index, t.coefficient))
        .collect()
}

#[test]
fn reduction_inverts_the_pivot_and_counts_terms_when_the_column_reduces_to_zero() {
    let boundaries = vec![
        column(&[(2, 1), (0, 1), (3, 2), (1, 4)]),
        column(&[(3, 4), (1, 3), (0, 2), (2, 2)]),
    ];
    let mut total = 2;
    let changes = reduce_with_basis(boundaries, 5, 5, "graded change", &mut total).unwrap();
    assert_eq!(total, 5);
    assert_eq!(terms(&changes[0]), [(0, 1)]);
    assert_eq!(terms(&changes[1]), [(0, 3), (1, 1)]);
}

#[test]
fn tied_edges_keep_reverse_rank_order_and_the_exact_term_budget() {
    let graph =
        SparseDistanceMatrix::from_triplets(3, &[(0, 1, 1.0), (1, 2, 1.0), (0, 2, 1.0)]).unwrap();
    for p in [2, 5, 32749] {
        let params = RipsParams::new(1).with_threshold(1.0).with_modulus(p);
        let mut limits = CertificateLimits {
            max_terms: 7,
            ..CertificateLimits::default()
        };
        let cert = ReductionCertificate::build(&graph, &params, limits).unwrap();
        let edges = cert.edge_columns();
        assert_eq!(terms(&edges[0]), [(0, 1)]);
        assert_eq!(terms(&edges[1]), [(0, p - 1), (1, 1)]);
        assert_eq!(terms(&edges[2]), [(0, 1), (1, p - 1), (2, 1)]);
        assert_eq!(terms(&cert.triangle_columns()[0]), [(0, 1)]);
        cert.verify(&graph, limits).unwrap();
        limits.max_terms -= 1;
        let error = ReductionCertificate::build(&graph, &params, limits).unwrap_err();
        assert_eq!(
            error.message(),
            "7 change-of-basis terms exceed the limit 6"
        );
        assert_eq!(cert.verify(&graph, limits).unwrap_err(), error);
    }
}
