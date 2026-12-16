use crate::ProofError;
use crate::linear::{Vector, affine_solution, column_equations, nullspace, rref};

use super::space::map_terms;
use super::{MapTerm, Space};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum ContinuationKind {
    Unique,
    Ambiguous,
    NoExtension,
    NoNonzeroContinuation,
}

pub(crate) struct Continuation {
    pub(crate) kind: ContinuationKind,
    pub(crate) target: Vec<MapTerm>,
    pub(crate) ambiguity: Vec<Vec<MapTerm>>,
}

pub(crate) fn continuation(
    old: &Space,
    new: &Space,
    common: &Space,
    selected: &[MapTerm],
    modulus: u32,
) -> Result<Continuation, ProofError> {
    Ok(solve_continuation(
        old.restriction_to(common, modulus)?,
        new.restriction_to(common, modulus)?,
        selected,
        modulus,
    ))
}

fn solve_continuation(
    old: Vec<Vector>,
    new: Vec<Vector>,
    selected: &[MapTerm],
    modulus: u32,
) -> Continuation {
    let (sources, targets) = continuation_relation(old, new, modulus);
    let selected = Vector(
        selected
            .iter()
            .map(|term| (term.target, term.coefficient))
            .collect(),
    );
    let Some((particular, kernel)) = affine_solution(&sources, &selected, modulus) else {
        return Continuation {
            kind: ContinuationKind::NoExtension,
            target: Vec::new(),
            ambiguity: Vec::new(),
        };
    };
    let target = particular.linear_combination(&targets, modulus);
    let ambiguity = rref(
        kernel
            .iter()
            .map(|coefficients| coefficients.linear_combination(&targets, modulus)),
        modulus,
    );
    let kind = if !ambiguity.is_empty() {
        ContinuationKind::Ambiguous
    } else if target.0.is_empty() {
        ContinuationKind::NoNonzeroContinuation
    } else {
        ContinuationKind::Unique
    };
    Continuation {
        kind,
        target: map_terms(&target),
        ambiguity: ambiguity.iter().map(map_terms).collect(),
    }
}

fn continuation_relation(
    old: Vec<Vector>,
    mut new: Vec<Vector>,
    modulus: u32,
) -> (Vec<Vector>, Vec<Vector>) {
    // Split the kernel of [old, -new] in basis order. Both projections
    // must use the same coefficients, including for zero columns.
    for column in &mut new {
        column.scale(modulus - 1, modulus);
    }
    let split = old.len();
    let size = split + new.len();
    let equations = column_equations(old.iter().chain(&new), modulus);
    drop((old, new));
    nullspace(equations, size, modulus)
        .map(|mut source| {
            let target = source
                .0
                .split_off(&split)
                .into_iter()
                .map(|(position, value)| (position - split, value))
                .collect();
            (source, Vector(target))
        })
        .unzip()
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeMap;

    use super::{ContinuationKind, MapTerm, Vector, solve_continuation};

    #[test]
    fn zero_columns_keep_their_positions_in_both_projections() {
        let old = vec![Vector(BTreeMap::from([(7, 2)])), Vector::default()];
        let new = vec![
            Vector::default(),
            Vector(BTreeMap::from([(7, 3)])),
            Vector(BTreeMap::from([(7, 1)])),
        ];
        let term = |target, coefficient| MapTerm {
            target,
            coefficient,
        };
        let result = solve_continuation(old, new, &[term(0, 3), term(1, 1)], 5);
        assert_eq!(result.kind, ContinuationKind::Ambiguous);
        assert_eq!(result.target, [term(1, 2)]);
        assert_eq!(
            result.ambiguity,
            [vec![term(0, 1)], vec![term(1, 1), term(2, 2)]]
        );
    }
}
