use std::collections::{BTreeMap, btree_map::Entry};
use std::ops::Range;

use crate::inverse_mod;

#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(crate) struct Vector(pub(crate) BTreeMap<usize, u32>);

impl Vector {
    /// Insert a residue. Zero leaves the previous coefficient unchanged.
    pub(crate) fn insert_nonzero(&mut self, position: usize, coefficient: u32) {
        if coefficient != 0 {
            self.0.insert(position, coefficient);
        }
    }

    /// Replace a coefficient modulo the prime. Zero clears the position.
    pub(crate) fn insert(&mut self, position: usize, coefficient: u32, modulus: u32) {
        let coefficient = coefficient % modulus;
        if coefficient == 0 {
            self.0.remove(&position);
        } else {
            self.0.insert(position, coefficient);
        }
    }

    fn add_scaled(&mut self, other: &Self, scale: u32, modulus: u32) {
        for (&position, &coefficient) in &other.0 {
            let old = self.0.get(&position).copied().unwrap_or(0);
            let product = u64::from(coefficient) * u64::from(scale);
            let next = (u64::from(old) + product) % u64::from(modulus);
            self.insert(position, next as u32, modulus);
        }
    }

    pub(crate) fn scale(&mut self, coefficient: u32, modulus: u32) {
        debug_assert!((1..modulus).contains(&coefficient));
        for value in self.0.values_mut() {
            *value = (u64::from(*value) * u64::from(coefficient) % u64::from(modulus)) as u32;
        }
    }

    pub(crate) fn linear_combination(&self, columns: &[Self], modulus: u32) -> Self {
        let mut image = Self::default();
        for (&position, &coefficient) in &self.0 {
            image.add_scaled(&columns[position], coefficient, modulus);
        }
        image
    }

    pub(crate) fn reduce(&mut self, basis: &[Self], modulus: u32) {
        for row in basis {
            self.eliminate(row, modulus);
        }
    }

    /// Clear the pivot of a normalized row and return the removed coefficient.
    pub(crate) fn eliminate(&mut self, row: &Self, modulus: u32) -> Option<u32> {
        let (&pivot, _) = row.0.first_key_value().expect("a basis row is nonzero");
        let coefficient = *self.0.get(&pivot)?;
        self.add_scaled(row, negate(coefficient, modulus), modulus);
        Some(coefficient)
    }
}

pub(crate) fn rank(rows: Vec<Vector>, modulus: u32) -> usize {
    Echelon::new(rows, modulus).rows.len()
}

pub(crate) fn rref(rows: impl IntoIterator<Item = Vector>, modulus: u32) -> Vec<Vector> {
    Echelon::new(rows, modulus)
        .into_reduced()
        .into_iter()
        .map(|(_, row)| row)
        .collect()
}

pub(crate) fn quotient_rank(
    relations: Vec<Vector>,
    images: impl IntoIterator<Item = Vector>,
    modulus: u32,
) -> usize {
    let mut span = Echelon::new(relations, modulus);
    let relation_rank = span.rows.len();
    for image in images {
        span.add(image);
    }
    span.rows.len() - relation_rank
}

pub(crate) fn nullspace(
    equations: impl IntoIterator<Item = Vector>,
    variables: usize,
    modulus: u32,
) -> impl Iterator<Item = Vector> {
    projected_nullspace(equations, variables, 0..variables, modulus)
}

pub(crate) fn projected_nullspace(
    equations: impl IntoIterator<Item = Vector>,
    variables: usize,
    coordinates: Range<usize>,
    modulus: u32,
) -> impl Iterator<Item = Vector> {
    let rows = Echelon::new(equations, modulus).into_reduced();
    kernel(rows, variables, coordinates, modulus)
}

/// Transpose the columns and omit empty equations.
pub(crate) fn column_equations<'a>(
    columns: impl IntoIterator<Item = &'a Vector>,
    modulus: u32,
) -> std::collections::btree_map::IntoValues<usize, Vector> {
    let mut equations = BTreeMap::<_, Vector>::new();
    for (variable, column) in columns.into_iter().enumerate() {
        for (&row, &coefficient) in &column.0 {
            equations
                .entry(row)
                .or_default()
                .insert(variable, coefficient, modulus);
        }
    }
    equations.into_values()
}

/// Solve for the pivot variables with all free variables set to zero.
pub(crate) fn affine_solution(
    columns: &[Vector],
    target: &Vector,
    modulus: u32,
) -> Option<(Vector, Vec<Vector>)> {
    let variables = columns.len();
    let equations = column_equations(columns.iter().chain([target]), modulus);
    let echelon = Echelon::new(equations, modulus);
    if echelon.rows.contains_key(&variables) {
        return None;
    }
    let rows = echelon.into_reduced();
    let particular = Vector(
        rows.iter()
            .filter_map(|(pivot, row)| row.0.get(&variables).map(|&value| (*pivot, value)))
            .collect(),
    );
    Some((
        particular,
        kernel(rows, variables, 0..variables, modulus).collect(),
    ))
}

// Free variables determine the basis order, even when a projection is zero.
fn kernel(
    rows: Vec<(usize, Vector)>,
    variables: usize,
    coordinates: Range<usize>,
    modulus: u32,
) -> impl Iterator<Item = Vector> {
    let first = rows.partition_point(|(pivot, _)| *pivot < coordinates.start);
    let end = rows.partition_point(|(pivot, _)| *pivot < coordinates.end);
    (0..variables).filter_map(move |free| {
        if rows
            .binary_search_by_key(&free, |(pivot, _)| *pivot)
            .is_ok()
        {
            return None;
        }
        let mut vector = Vector::default();
        if coordinates.contains(&free) {
            vector.insert(free, 1, modulus);
        }
        for (pivot, row) in &rows[first..end] {
            if let Some(&coefficient) = row.0.get(&free) {
                vector.insert(*pivot, negate(coefficient, modulus), modulus);
            }
        }
        Some(vector)
    })
}

struct Echelon {
    rows: BTreeMap<usize, Vector>,
    modulus: u32,
}

impl Echelon {
    fn new(rows: impl IntoIterator<Item = Vector>, modulus: u32) -> Self {
        let mut echelon = Self {
            rows: BTreeMap::new(),
            modulus,
        };
        for row in rows {
            echelon.add(row);
        }
        echelon
    }

    fn add(&mut self, mut row: Vector) {
        while let Some((&pivot, &coefficient)) = row.0.first_key_value() {
            match self.rows.entry(pivot) {
                Entry::Occupied(entry) => {
                    row.add_scaled(entry.get(), negate(coefficient, self.modulus), self.modulus);
                }
                Entry::Vacant(entry) => {
                    row.scale(
                        inverse_mod(u64::from(coefficient), u64::from(self.modulus)) as u32,
                        self.modulus,
                    );
                    entry.insert(row);
                    return;
                }
            }
        }
    }

    fn into_reduced(self) -> Vec<(usize, Vector)> {
        let mut rows = self.rows.into_iter().collect::<Vec<_>>();
        for position in (1..rows.len()).rev() {
            let (before, after) = rows.split_at_mut(position);
            let (pivot, normalized) = &after[0];
            for (_, row) in before {
                if let Some(&coefficient) = row.0.get(pivot) {
                    row.add_scaled(normalized, negate(coefficient, self.modulus), self.modulus);
                }
            }
        }
        rows
    }
}

pub(crate) fn negate(value: u32, modulus: u32) -> u32 {
    if value == 0 { 0 } else { modulus - value }
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeMap;

    use super::{Vector, affine_solution, projected_nullspace, rref};

    #[test]
    fn a_zero_residue_only_clears_a_position_on_replacement() {
        let mut row = Vector::default();
        row.insert(3, 7, 5);
        row.insert_nonzero(3, 0);
        assert_eq!(row.0[&3], 2);
        row.insert(3, 5, 5);
        assert!(row.0.is_empty());
    }

    #[test]
    fn reduction_orders_pivots_and_projection_keeps_free_variable_order() {
        let equations = [
            Vector(BTreeMap::from([(3, 2), (4, 4)])),
            Vector(BTreeMap::from([(1, 3), (2, 1), (3, 1)])),
        ];
        assert_eq!(
            rref(equations.clone(), 5),
            [
                Vector(BTreeMap::from([(1, 1), (2, 2), (4, 1)])),
                Vector(BTreeMap::from([(3, 1), (4, 2)])),
            ]
        );
        let projected = projected_nullspace(equations, 6, 1..4, 5).collect::<Vec<_>>();
        assert_eq!(
            projected,
            [
                Vector::default(),
                Vector(BTreeMap::from([(1, 3), (2, 1)])),
                Vector(BTreeMap::from([(1, 4), (3, 3)])),
                Vector::default(),
            ]
        );
    }

    #[test]
    fn affine_solution_reduces_sparse_output_rows_in_order() {
        let columns = [
            Vector(BTreeMap::from([(0, 1), (4, 1)])),
            Vector(BTreeMap::from([(0, 1), (4, 1)])),
        ];
        let (particular, kernel) = affine_solution(&columns, &Vector::default(), 5).unwrap();
        assert!(particular.0.is_empty());
        assert_eq!(kernel, vec![Vector(BTreeMap::from([(0, 4), (1, 1)]))]);
    }

    #[test]
    fn affine_solution_rejects_a_target_outside_the_column_image() {
        let columns = [Vector(BTreeMap::from([(0, 1), (4, 1)]))];
        let target = Vector(BTreeMap::from([(0, 1), (4, 1), (6, 1)]));
        assert!(affine_solution(&columns, &target, 5).is_none());
    }
}
