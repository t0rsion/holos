use std::collections::BTreeMap;

use crate::certificate::{CertificateError, CertificateLimits};
use crate::filtration::{FilteredSimplex, FilteredSimplicialComplex, ScalarGrade};

type Simplex = FilteredSimplex<ScalarGrade>;

pub(crate) struct GradedComplex<'a> {
    pub(super) simplices: Vec<Vec<&'a Simplex>>,
    faces: Vec<Vec<usize>>,
}

impl<'a> GradedComplex<'a> {
    pub(crate) fn from_filtered(
        input: &'a FilteredSimplicialComplex<ScalarGrade>,
        max_dim: usize,
        limits: CertificateLimits,
    ) -> Result<Self, CertificateError> {
        if max_dim > limits.max_dimension || max_dim >= input.max_dimension() {
            return Err(CertificateError::new(
                "explicit complex does not cover the requested homology dimensions",
            ));
        }
        if input.vertex_labels().len() > limits.max_vertices {
            return Err(CertificateError::new(
                "explicit complex exceeds the vertex limit",
            ));
        }
        let mut simplices = Vec::with_capacity(max_dim + 2);
        for dimension in 0..=max_dim + 1 {
            let source = &input.simplices()[dimension];
            if source.len() > limits.simplex_limit(dimension) {
                return Err(CertificateError::new(format!(
                    "explicit complex dimension {dimension} exceeds its simplex limit"
                )));
            }
            let mut ordered: Vec<_> = source.iter().collect();
            ordered.sort_unstable_by(|a, b| {
                a.grade()
                    .value()
                    .total_cmp(&b.grade().value())
                    .then_with(|| b.vertices().iter().rev().cmp(a.vertices().iter().rev()))
            });
            simplices.push(ordered);
        }
        let faces = simplices
            .windows(2)
            .enumerate()
            .map(|(dim, levels)| face_rows(&levels[0], &levels[1], dim + 2))
            .collect::<Result<_, _>>()?;
        Ok(Self { simplices, faces })
    }

    pub(super) fn boundary(
        &self,
        dimension: usize,
        column: usize,
        modulus: u32,
    ) -> impl Iterator<Item = (usize, u64)> {
        let width = dimension + 1;
        let start = column * width;
        self.faces[dimension - 1][start..start + width]
            .iter()
            .enumerate()
            .map(move |(i, &row)| {
                (
                    row,
                    if i % 2 == 0 {
                        1
                    } else {
                        u64::from(modulus - 1)
                    },
                )
            })
    }
}

// Each column lists faces in order of the vertex removed. Its position
// determines the sign, even if the faces have different filtration grades.
fn face_rows(
    lower: &[&Simplex],
    upper: &[&Simplex],
    width: usize,
) -> Result<Vec<usize>, CertificateError> {
    let rows: BTreeMap<_, _> = lower
        .iter()
        .enumerate()
        .map(|(i, simplex)| (simplex.vertices(), i))
        .collect();
    let mut faces = Vec::with_capacity(width * upper.len());
    let mut face = Vec::with_capacity(width - 1);
    for simplex in upper {
        let vertices = simplex.vertices();
        for removed in 0..width {
            face.clear();
            face.extend_from_slice(&vertices[..removed]);
            face.extend_from_slice(&vertices[removed + 1..]);
            let &row = rows
                .get(face.as_slice())
                .ok_or_else(|| CertificateError::new("simplex boundary omits a face"))?;
            faces.push(row);
        }
    }
    Ok(faces)
}
