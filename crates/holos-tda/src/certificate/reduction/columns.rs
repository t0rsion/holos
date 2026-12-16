//! Sparse column arithmetic and reduction state.

use rustc_hash::FxHashMap;

use super::super::model::{CertificateResult, CertificateTerm, ChangeColumn};
use super::super::verify::inverse_mod;
use super::add_matrix_terms;

// Rows increase strictly. Each coefficient lies in 1..modulus.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(crate) struct SparseColumn(Vec<(usize, u64)>);

impl SparseColumn {
    pub(crate) fn with_capacity(count: usize) -> Self {
        Self(Vec::with_capacity(count))
    }

    fn unit(index: usize) -> Self {
        Self(vec![(index, 1)])
    }

    fn compact(mut self) -> Self {
        self.0.shrink_to_fit();
        self
    }

    pub(crate) fn iter(&self) -> impl ExactSizeIterator<Item = (usize, u64)> + Clone {
        self.0.iter().copied()
    }

    pub(crate) fn insert(&mut self, index: usize, coefficient: u64) {
        if coefficient != 0 {
            self.update(index, |_| coefficient);
        }
    }

    fn update(&mut self, index: usize, change: impl FnOnce(u64) -> u64) {
        let slot = self.0.binary_search_by_key(&index, |&(row, _)| row);
        let value = change(slot.map_or(0, |i| self.0[i].1));
        match (slot, value) {
            (Ok(i), 0) => {
                self.0.remove(i);
            }
            (Ok(i), _) => self.0[i].1 = value,
            (Err(_), 0) => {}
            (Err(i), _) => self.0.insert(i, (index, value)),
        }
    }

    pub(in crate::certificate) fn pivot(&self) -> Option<(usize, u64)> {
        self.0.last().copied()
    }

    fn add_term(&mut self, index: usize, delta: u64, modulus: u64) {
        self.update(index, |value| residue(value + delta, modulus));
    }

    fn add_scaled(&mut self, source: &Self, factor: u64, modulus: u64) {
        if factor == 0 {
            return;
        }
        if source.0.len() <= 3 {
            // Cancel the pivot before inserting lower rows.
            for &(index, value) in source.0.iter().rev() {
                self.add_term(index, factor * value, modulus);
            }
        } else {
            self.merge_scaled(source, factor, modulus);
        }
    }

    fn merge_scaled(&mut self, source: &Self, factor: u64, modulus: u64) {
        let mut read = self.0.len();
        let mut write = read + source.0.len();
        self.0.resize(write, (0, 0));
        // The gap before the output has room for every unread source row.
        for &(index, coefficient) in source.0.iter().rev() {
            while read > 0 && self.0[read - 1].0 > index {
                read -= 1;
                write -= 1;
                self.0[write] = self.0[read];
            }
            let mut sum = factor * coefficient;
            if read > 0 && self.0[read - 1].0 == index {
                read -= 1;
                sum += self.0[read].1;
            }
            let value = residue(sum, modulus);
            if value != 0 {
                write -= 1;
                self.0[write] = (index, value);
            }
        }
        if write != read {
            self.0.copy_within(write.., read);
            self.0.truncate(self.0.len() - (write - read));
        }
    }
}

fn residue(sum: u64, modulus: u64) -> u64 {
    if modulus == 2 { sum & 1 } else { sum % modulus }
}

struct Reducer {
    column: SparseColumn,
    transform: usize,
    inverse: u64,
}

pub(crate) fn reduce_with_basis(
    boundaries: impl IntoIterator<Item = SparseColumn>,
    modulus: u32,
    max_terms: usize,
    label: &str,
    total_terms: &mut usize,
) -> CertificateResult<Vec<ChangeColumn>> {
    let basis = reduce_columns(
        boundaries,
        modulus,
        max_terms,
        label,
        total_terms,
        Keep::All,
        |_, _, _| Ok(()),
    )?;
    Ok(basis
        .into_iter()
        .map(|column| column.change_column())
        .collect())
}

pub(in crate::certificate) enum Keep {
    All,
    Pivots,
}

pub(in crate::certificate) fn reduce_columns(
    boundaries: impl IntoIterator<Item = SparseColumn>,
    modulus: u32,
    max_terms: usize,
    label: &str,
    total_terms: &mut usize,
    keep: Keep,
    mut visit: impl FnMut(usize, &SparseColumn, &SparseColumn) -> CertificateResult<()>,
) -> CertificateResult<Vec<SparseColumn>> {
    let boundaries = boundaries.into_iter();
    let mut basis = match keep {
        Keep::All => Vec::with_capacity(boundaries.size_hint().0),
        Keep::Pivots => Vec::new(),
    };
    let modulus = u64::from(modulus);
    let mut reducers = FxHashMap::<usize, Reducer>::default();
    for (index, mut column) in boundaries.enumerate() {
        let mut transform = SparseColumn::unit(index);
        while let Some((pivot, coefficient)) = column.pivot() {
            let Some(owner) = reducers.get(&pivot) else {
                break;
            };
            let factor = modulus - coefficient * owner.inverse % modulus;
            column.add_scaled(&owner.column, factor, modulus);
            transform.add_scaled(&basis[owner.transform], factor, modulus);
        }
        add_matrix_terms(total_terms, transform.iter().len(), max_terms, label)?;
        visit(index, &column, &transform)?;
        // Only a nonzero reduced column can cancel a later pivot.
        if let Some((pivot, coefficient)) = column.pivot() {
            reducers.insert(
                pivot,
                Reducer {
                    column: column.compact(),
                    transform: basis.len(),
                    inverse: inverse_mod(coefficient, modulus),
                },
            );
        } else if matches!(keep, Keep::Pivots) {
            continue;
        }
        basis.push(transform.compact());
    }
    Ok(basis)
}

impl SparseColumn {
    pub(in crate::certificate) fn change_column(&self) -> ChangeColumn {
        ChangeColumn {
            terms: self
                .iter()
                .map(|(index, coefficient)| CertificateTerm {
                    index,
                    coefficient: coefficient as u32,
                })
                .collect(),
        }
    }
}

#[cfg(test)]
mod tests;
