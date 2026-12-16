//! Class-extension fibers and connected atlas regions.

use std::collections::{BTreeMap, VecDeque};

use crate::Result;

use super::linear::{coordinate_vector, public_terms};
use super::{Bigrade, BipersistenceModule, BipersistenceTerm};
use crate::linear::{SparseVector, affine_solution};

/// Classification of the affine extension fiber at one grid node.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum ClassExtensionKind {
    /// The base class has one extension.
    Unique,
    /// The base class has an affine family of extensions.
    Ambiguous,
    /// The base class has no extension.
    NoExtension,
}

/// Exact extension fiber of one base class at one grid node.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ClassExtension {
    /// Target grid node.
    pub grade: Bigrade,
    /// Classification of the affine fiber.
    pub kind: ClassExtensionKind,
    /// Unique extension or one canonical affine base point.
    pub class: Vec<BipersistenceTerm>,
    /// Canonical basis for the affine direction.
    pub ambiguity: Vec<Vec<BipersistenceTerm>>,
}

/// Connected region with one extension classification and ambiguity rank.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ClassExtensionRegion {
    /// Stable zero-based region position.
    pub region_index: usize,
    /// Shared extension classification.
    pub kind: ClassExtensionKind,
    /// Dimension of the affine direction.
    pub ambiguity_rank: usize,
    /// Region grades in lexicographic order.
    pub grades: Vec<Bigrade>,
}

/// Exact class-extension atlas over an upper parameter cone.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CohomologyClassAtlas {
    /// Grade at which the selected class is defined.
    pub base_grade: Bigrade,
    /// Nonzero class in the base node's canonical basis.
    pub base_class: Vec<BipersistenceTerm>,
    /// Extension fiber at every grade above the base.
    pub extensions: Vec<ClassExtension>,
    /// Four-neighbor connected regions of equal fiber type and dimension.
    pub regions: Vec<ClassExtensionRegion>,
}

impl BipersistenceModule {
    /// Compute all extensions of one nonzero class over its upper parameter cone.
    pub fn class_atlas(
        &self,
        base_grade: Bigrade,
        base_class: &[BipersistenceTerm],
    ) -> Result<CohomologyClassAtlas> {
        self.validate_grade(base_grade)?;
        let base = coordinate_vector(
            base_class,
            self.node(base_grade)?.rank,
            self.modulus(),
            "bipersistence base class coordinates are not canonical",
        )?;
        if base.is_zero() {
            return Err(crate::Error::InvalidInput(
                "a bipersistence class atlas needs a nonzero base class".into(),
            ));
        }
        let width = self.density_count() - base_grade.density();
        let mut extensions: Vec<ClassExtension> =
            Vec::with_capacity((self.scale_count() - base_grade.scale()) * width);
        // The base is fixed. Equal target graphs give the same canonical
        // basis and restriction to the base, hence the same affine fiber.
        let mut positions = BTreeMap::<usize, usize>::new();
        for scale in base_grade.scale()..self.scale_count() {
            for density in base_grade.density()..self.density_count() {
                let grade = Bigrade::new(scale, density);
                let state = self.space_position(grade);
                let extension = if let Some(&index) = positions.get(&state) {
                    ClassExtension {
                        grade,
                        ..extensions[index].clone()
                    }
                } else {
                    positions.insert(state, extensions.len());
                    self.extension_at_grade(base_grade, grade, &base)?
                };
                extensions.push(extension);
            }
        }
        let regions = extension_regions(width, &extensions);
        Ok(CohomologyClassAtlas {
            base_grade,
            base_class: public_terms(&base),
            extensions,
            regions,
        })
    }

    fn extension_at_grade(
        &self,
        base_grade: Bigrade,
        grade: Bigrade,
        base: &SparseVector,
    ) -> Result<ClassExtension> {
        let linear = self.linear_map(base_grade, grade)?;
        let (kind, class, ambiguity) = match affine_solution(
            &linear.columns,
            base,
            linear.target_rank,
            u64::from(self.modulus()),
        ) {
            None => (ClassExtensionKind::NoExtension, Vec::new(), Vec::new()),
            Some((particular, kernel)) if kernel.is_empty() => (
                ClassExtensionKind::Unique,
                public_terms(&particular),
                Vec::new(),
            ),
            Some((particular, kernel)) => (
                ClassExtensionKind::Ambiguous,
                public_terms(&particular),
                kernel.iter().map(public_terms).collect(),
            ),
        };
        Ok(ClassExtension {
            grade,
            kind,
            class,
            ambiguity,
        })
    }
}

fn extension_regions(width: usize, extensions: &[ClassExtension]) -> Vec<ClassExtensionRegion> {
    let mut visited = vec![false; extensions.len()];
    let mut regions = Vec::new();
    for (start, extension) in extensions.iter().enumerate() {
        if visited[start] {
            continue;
        }
        visited[start] = true;
        let label = (extension.kind, extension.ambiguity.len());
        let mut queue = VecDeque::from([start]);
        let mut grades = Vec::new();
        while let Some(index) = queue.pop_front() {
            grades.push(extensions[index].grade);
            for neighbor in grid_neighbors(index, width, extensions.len()) {
                let candidate = &extensions[neighbor];
                if !visited[neighbor] && (candidate.kind, candidate.ambiguity.len()) == label {
                    visited[neighbor] = true;
                    queue.push_back(neighbor);
                }
            }
        }
        grades.sort_unstable();
        regions.push(ClassExtensionRegion {
            region_index: regions.len(),
            kind: label.0,
            ambiguity_rank: label.1,
            grades,
        });
    }
    regions
}

fn grid_neighbors(index: usize, width: usize, len: usize) -> impl Iterator<Item = usize> {
    let column = index % width;
    [
        index.checked_sub(width),
        (index + width < len).then_some(index + width),
        (column > 0).then(|| index - 1),
        (column + 1 < width).then_some(index + 1),
    ]
    .into_iter()
    .flatten()
}
