//! Sparse linear systems over a prime field. Vectors store nonzero residues.

use std::collections::{BTreeMap, btree_map::Entry};

#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(crate) struct SparseVector(pub(crate) BTreeMap<usize, u32>);

impl SparseVector {
    pub(crate) fn insert(&mut self, position: usize, coefficient: u32) {
        if coefficient != 0 {
            self.0.insert(position, coefficient);
        }
    }

    pub(crate) fn leading(&self) -> Option<(usize, u32)> {
        self.0.first_key_value().map(|(&key, &value)| (key, value))
    }

    pub(crate) fn is_zero(&self) -> bool {
        self.0.is_empty()
    }

    pub(crate) fn add_scaled(&mut self, source: &Self, factor: u64, modulus: u64) {
        if factor == 0 {
            return;
        }
        for (&position, &coefficient) in &source.0 {
            self.add_term(position, factor * u64::from(coefficient), modulus);
        }
    }

    pub(crate) fn add_term(&mut self, position: usize, value: u64, modulus: u64) {
        match self.0.entry(position) {
            Entry::Occupied(mut entry) => {
                let next = (u64::from(*entry.get()) + value) % modulus;
                if next == 0 {
                    entry.remove();
                } else {
                    entry.insert(next as u32);
                }
            }
            Entry::Vacant(entry) => {
                let next = value % modulus;
                if next != 0 {
                    entry.insert(next as u32);
                }
            }
        }
    }

    pub(crate) fn scale(&mut self, factor: u64, modulus: u64) {
        for coefficient in self.0.values_mut() {
            *coefficient = (u64::from(*coefficient) * factor % modulus) as u32;
        }
    }
}

pub(crate) fn rref(rows: Vec<SparseVector>, modulus: u64) -> Vec<SparseVector> {
    let mut reduced = BTreeMap::<usize, SparseVector>::new();
    for (pivot, mut row) in echelon(rows, modulus).into_iter().rev() {
        // Eliminating one pivot cannot change any other pivot coefficient.
        let eliminations = row
            .0
            .iter()
            .filter_map(|(column, &coefficient)| {
                reduced
                    .get(column)
                    .map(|existing| (existing, modulus - u64::from(coefficient)))
            })
            .collect::<Vec<_>>();
        for (existing, factor) in eliminations {
            row.add_scaled(existing, factor, modulus);
        }
        reduced.insert(pivot, row);
    }
    reduced.into_values().collect()
}

pub(crate) fn row_rank(rows: Vec<SparseVector>, modulus: u64) -> usize {
    echelon(rows, modulus).len()
}

fn echelon(rows: Vec<SparseVector>, modulus: u64) -> BTreeMap<usize, SparseVector> {
    let mut span = BTreeMap::new();
    extend(&mut span, rows, modulus);
    span
}

pub(crate) fn extend(
    echelon: &mut BTreeMap<usize, SparseVector>,
    rows: impl IntoIterator<Item = SparseVector>,
    modulus: u64,
) {
    for mut row in rows {
        while let Some((pivot, coefficient)) = row.leading() {
            match echelon.entry(pivot) {
                Entry::Occupied(entry) => {
                    row.add_scaled(entry.get(), modulus - u64::from(coefficient), modulus);
                }
                Entry::Vacant(entry) => {
                    row.scale(inverse_mod(u64::from(coefficient), modulus), modulus);
                    entry.insert(row);
                    break;
                }
            }
        }
    }
}

pub(crate) fn reduce_by_basis(row: &mut SparseVector, basis: &[SparseVector], modulus: u64) {
    for existing in basis {
        let Some((pivot, _)) = existing.leading() else {
            continue;
        };
        if let Some(&coefficient) = row.0.get(&pivot) {
            row.add_scaled(existing, modulus - u64::from(coefficient), modulus);
        }
    }
}

/// Source coefficients whose two linear combinations have equal images.
///
/// With old coordinates before new ones, each row ends in a unit free
/// coordinate. Rows occur in increasing order of that coordinate.
pub(crate) fn full_relation(
    old: &[SparseVector],
    new: &[SparseVector],
    modulus: u64,
) -> Vec<(SparseVector, SparseVector)> {
    let mut equations = BTreeMap::<usize, SparseVector>::new();
    for (variable, image) in old.iter().enumerate() {
        for (&coordinate, &coefficient) in &image.0 {
            equations
                .entry(coordinate)
                .or_default()
                .insert(variable, coefficient);
        }
    }
    for (offset, image) in new.iter().enumerate() {
        for (&coordinate, &coefficient) in &image.0 {
            equations.entry(coordinate).or_default().insert(
                old.len() + offset,
                (modulus - u64::from(coefficient)) as u32,
            );
        }
    }
    nullspace(
        equations.into_values().collect(),
        old.len() + new.len(),
        modulus,
    )
    .into_iter()
    .map(|relation| {
        let mut old_source = SparseVector::default();
        for (&position, &coefficient) in relation.0.range(..old.len()) {
            old_source.insert(position, coefficient);
        }
        let mut new_source = SparseVector::default();
        for (&position, &coefficient) in relation.0.range(old.len()..) {
            new_source.insert(position - old.len(), coefficient);
        }
        (old_source, new_source)
    })
    .collect()
}

pub(crate) fn nullspace(
    equations: Vec<SparseVector>,
    variables: usize,
    modulus: u64,
) -> Vec<SparseVector> {
    let equations = rref(equations, modulus);
    nullspace_from_reduced(&equations, variables, modulus)
}

fn nullspace_from_reduced(
    equations: &[SparseVector],
    variables: usize,
    modulus: u64,
) -> Vec<SparseVector> {
    let pivots: Vec<_> = equations
        .iter()
        .map(|row| row.leading().expect("a reduced row has a pivot").0)
        .collect();
    let mut next_pivot = pivots.iter().copied().peekable();
    let mut basis = Vec::new();
    for free in (0..variables).filter(|position| next_pivot.next_if_eq(position).is_none()) {
        let mut vector = SparseVector::default();
        vector.insert(free, 1);
        basis.push(vector);
    }
    for (equation, pivot) in equations.iter().zip(pivots.iter().copied()) {
        // Skip the leading pivot and any augmented right-hand side.
        for (&free, &coefficient) in equation.0.range(..variables).skip(1) {
            let position = free - pivots.partition_point(|&pivot| pivot < free);
            basis[position].insert(pivot, (modulus - u64::from(coefficient)) as u32);
        }
    }
    basis
}

/// Solve a column system on the first `coordinates` rows, with free variables set to zero.
pub(crate) fn affine_solution(
    columns: &[SparseVector],
    target: &SparseVector,
    coordinates: usize,
    modulus: u64,
) -> Option<(SparseVector, Vec<SparseVector>)> {
    let variables = columns.len();
    let mut equations = BTreeMap::<usize, SparseVector>::new();
    for (variable, column) in columns.iter().chain([target]).enumerate() {
        for (&position, &value) in column.0.range(..coordinates) {
            equations
                .entry(position)
                .or_default()
                .insert(variable, value);
        }
    }
    let reduced = rref(equations.into_values().collect(), modulus);
    let mut particular = SparseVector::default();
    for row in &reduced {
        let pivot = row.leading().expect("a reduced row has a pivot").0;
        if pivot == variables {
            return None;
        }
        if let Some(&value) = row.0.get(&variables) {
            particular.insert(pivot, value);
        }
    }
    Some((
        particular,
        nullspace_from_reduced(&reduced, variables, modulus),
    ))
}

pub(crate) fn inverse_mod(value: u64, modulus: u64) -> u64 {
    let mut result = 1u64;
    let mut base = value;
    let mut exponent = modulus - 2;
    while exponent > 0 {
        if exponent & 1 == 1 {
            result = result * base % modulus;
        }
        base = base * base % modulus;
        exponent >>= 1;
    }
    result
}

#[cfg(test)]
mod tests;
