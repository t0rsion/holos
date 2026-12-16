//! Exact finite H1 modules over a degree-Rips parameter grid.
//!
//! The module stores every canonical cohomology space and every cover
//! restriction. This is a complete representation on the declared finite
//! grid. It is not a minimal bigraded presentation or a free resolution.

mod atlas;
mod circular;
mod linear;
mod module;
mod queries;

pub use atlas::{ClassExtension, ClassExtensionKind, ClassExtensionRegion, CohomologyClassAtlas};
pub use circular::{
    CircularCoordinateFamily, CircularCoordinateFamilyEntry, CircularCoordinateFamilyStatus,
};
pub use module::BipersistenceModule;

use crate::bifiltration::Bigrade;
use crate::cohomology::{CohomologyLimits, CohomologySpaceId};
use crate::{Error, Result};

/// Resource limits for one finite bipersistence module.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub struct BipersistenceLimits {
    /// Largest accepted grid-node count.
    pub max_nodes: usize,
    /// Largest accepted cover-map count.
    pub max_cover_maps: usize,
    /// Largest sum of cohomology ranks across all nodes.
    pub max_total_rank: usize,
    /// Largest total nonzero coefficient count across cover maps.
    pub max_map_terms: usize,
    /// Largest direct-sum dimension used by one generalized rank query.
    pub max_linear_variables: usize,
    /// Largest sparse coefficient count admitted by one generalized rank query.
    pub max_linear_terms: usize,
    /// Limits for each canonical cohomology space.
    pub cohomology: CohomologyLimits,
}

impl Default for BipersistenceLimits {
    fn default() -> Self {
        Self {
            max_nodes: 100_000,
            max_cover_maps: 200_000,
            max_total_rank: 10_000_000,
            max_map_terms: 100_000_000,
            max_linear_variables: 100_000,
            max_linear_terms: 100_000_000,
            cohomology: CohomologyLimits::default(),
        }
    }
}

/// One canonical vector-space node of a finite bipersistence module.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct BipersistenceNode {
    /// Position in the parameter grid.
    pub grade: Bigrade,
    /// Content identifier of the canonical cohomology space.
    pub space: CohomologySpaceId,
    /// Dimension of `H¹` at this grade.
    pub rank: usize,
}

/// One nonzero coefficient in canonical basis coordinates.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct BipersistenceTerm {
    /// Zero-based canonical basis position.
    pub basis_index: usize,
    /// Coefficient in `1..modulus`.
    pub coefficient: u32,
}

/// Image of one source basis vector under a module map.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BipersistenceMapColumn {
    /// Zero-based source basis position.
    pub source_basis_index: usize,
    /// Nonzero target coordinates in ascending basis order.
    pub image: Vec<BipersistenceTerm>,
}

/// Exact contravariant `H¹` map between comparable grid nodes.
///
/// `lower_grade` precedes `upper_grade`. The map runs from the cohomology at
/// `upper_grade` to the cohomology at `lower_grade`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BipersistenceMap {
    /// Smaller filtration grade and map target.
    pub lower_grade: Bigrade,
    /// Larger filtration grade and map source.
    pub upper_grade: Bigrade,
    /// Canonical source space at `upper_grade`.
    pub source_space: CohomologySpaceId,
    /// Canonical target space at `lower_grade`.
    pub target_space: CohomologySpaceId,
    /// Rank of the linear map.
    pub rank: usize,
    /// Columns in source basis order.
    pub columns: Vec<BipersistenceMapColumn>,
}

/// One closed rectangle in the finite parameter grid.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct BipersistenceRectangle {
    /// Coordinatewise minimum corner.
    pub lower: Bigrade,
    /// Coordinatewise maximum corner.
    pub upper: Bigrade,
}

impl BipersistenceRectangle {
    /// Construct a rectangle with comparable corners.
    pub fn new(lower: Bigrade, upper: Bigrade) -> Result<Self> {
        if !lower.precedes(upper) {
            return Err(Error::InvalidInput(
                "a bipersistence rectangle needs comparable corners".into(),
            ));
        }
        Ok(Self { lower, upper })
    }
}

/// One finite connected region of the parameter grid.
///
/// Grades are canonicalized in lexicographic order. The module query checks
/// that every grade lies on its grid and that the comparability graph is
/// connected. The region need not have a minimum or a maximum.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub struct BipersistenceRegion {
    grades: Vec<Bigrade>,
}

impl BipersistenceRegion {
    /// Construct a nonempty region from distinct grades.
    pub fn new(mut grades: Vec<Bigrade>) -> Result<Self> {
        grades.sort_unstable();
        if grades.is_empty() {
            return Err(Error::InvalidInput(
                "a bipersistence region needs at least one grade".into(),
            ));
        }
        if grades.windows(2).any(|pair| pair[0] == pair[1]) {
            return Err(Error::InvalidInput(
                "bipersistence region grades must be distinct".into(),
            ));
        }
        Ok(Self { grades })
    }

    /// Canonical grades in lexicographic order.
    pub fn grades(&self) -> &[Bigrade] {
        &self.grades
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::SparseDistanceMatrix;
    use crate::bifiltration::{DegreeRipsBifiltration, DegreeRipsParams};
    use crate::circular::CircularCoordinateParams;

    fn square_with_diagonals() -> SparseDistanceMatrix {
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

    fn module(graph: &SparseDistanceMatrix, modulus: u32) -> BipersistenceModule {
        let degree_rips =
            DegreeRipsBifiltration::from_graph(graph, DegreeRipsParams::default()).unwrap();
        BipersistenceModule::from_degree_rips(&degree_rips, modulus, BipersistenceLimits::default())
            .unwrap()
    }

    fn cycle_grid(minimum_degrees: Vec<usize>) -> DegreeRipsBifiltration {
        let cycle = SparseDistanceMatrix::from_triplets(
            4,
            &[(0, 1, 1.0), (1, 2, 1.0), (2, 3, 1.0), (0, 3, 1.0)],
        )
        .unwrap();
        DegreeRipsBifiltration::from_graph_on_grid(
            &cycle,
            vec![1.0, 2.0, 3.0],
            minimum_degrees,
            DegreeRipsParams {
                threshold: Some(3.0),
                ..DegreeRipsParams::default()
            },
        )
        .unwrap()
    }

    #[test]
    fn builds_commuting_degree_rips_module() {
        let module = module(&square_with_diagonals(), 47);
        assert_eq!(module.scales(), &[0.0, 1.0, 2.0]);
        assert_eq!(module.minimum_degrees(), &[3, 2, 1, 0]);
        assert_eq!(module.nodes().len(), 12);
        assert_eq!(module.cover_maps().len(), 17);
        assert_eq!(module.node(Bigrade::new(1, 1)).unwrap().rank, 1);
        assert_eq!(module.node(Bigrade::new(2, 0)).unwrap().rank, 0);
        assert_eq!(
            module
                .map_rank(Bigrade::new(1, 1), Bigrade::new(2, 1))
                .unwrap(),
            0
        );
    }

    #[test]
    fn repeated_graph_states_keep_exact_node_and_map_content() {
        let degree_rips = cycle_grid(vec![3, 0]);
        let module =
            BipersistenceModule::from_degree_rips(&degree_rips, 47, BipersistenceLimits::default())
                .unwrap();
        let expected_edges: Vec<(usize, usize, u64)> =
            vec![(0, 1, 0), (0, 3, 0), (1, 2, 0), (2, 3, 0)];
        let empty_space = module.cohomology_space(Bigrade::new(0, 0)).unwrap().id();
        let cycle_space = module.cohomology_space(Bigrade::new(0, 1)).unwrap().id();
        for scale in 0..3 {
            assert_eq!(
                module
                    .cohomology_space(Bigrade::new(scale, 0))
                    .unwrap()
                    .id(),
                empty_space
            );
            let graph = module.h1_graph(Bigrade::new(scale, 1)).unwrap();
            assert_eq!(graph.len(), 4);
            assert_eq!(
                graph
                    .edges()
                    .map(|(u, v, value)| (u, v, value.to_bits()))
                    .collect::<Vec<_>>(),
                expected_edges
            );
            assert_eq!(
                module
                    .cohomology_space(Bigrade::new(scale, 1))
                    .unwrap()
                    .id(),
                cycle_space
            );
        }
        assert_eq!(module.nodes().len(), 6);
        assert_eq!(module.cover_maps().len(), 7);
        assert_eq!(module.node(Bigrade::new(0, 1)).unwrap().rank, 1);
        for scale in 0..2 {
            let map = module
                .cover_map(Bigrade::new(scale, 1), Bigrade::new(scale + 1, 1))
                .unwrap();
            assert_eq!(map.rank, 1);
            assert_eq!(map.source_space, cycle_space);
            assert_eq!(map.target_space, cycle_space);
            assert_eq!(
                map.columns,
                vec![BipersistenceMapColumn {
                    source_basis_index: 0,
                    image: vec![BipersistenceTerm {
                        basis_index: 0,
                        coefficient: 1,
                    }],
                }]
            );
        }
        for scale in 0..3 {
            let map = module
                .cover_map(Bigrade::new(scale, 0), Bigrade::new(scale, 1))
                .unwrap();
            assert_eq!(map.rank, 0);
            assert_eq!(map.source_space, cycle_space);
            assert_eq!(map.target_space, empty_space);
            assert_eq!(map.columns.len(), 1);
            assert!(map.columns[0].image.is_empty());
        }
    }

    #[test]
    fn repeated_states_still_count_every_node_and_map_term() {
        let degree_rips = cycle_grid(vec![3, 0]);
        let mut limits = BipersistenceLimits {
            max_total_rank: 2,
            ..BipersistenceLimits::default()
        };
        assert!(BipersistenceModule::from_degree_rips(&degree_rips, 47, limits).is_err());

        limits = BipersistenceLimits {
            max_map_terms: 1,
            ..BipersistenceLimits::default()
        };
        assert!(BipersistenceModule::from_degree_rips(&degree_rips, 47, limits).is_err());
    }

    #[test]
    fn isolated_vertices_remain_in_empty_h1_graphs() {
        let graph =
            SparseDistanceMatrix::from_triplets(4, &[(0, 1, 1.0), (0, 2, 1.0), (0, 3, 1.0)])
                .unwrap();
        let degree_rips = DegreeRipsBifiltration::from_graph_on_grid(
            &graph,
            vec![1.0],
            vec![2, 0],
            DegreeRipsParams {
                threshold: Some(1.0),
                ..DegreeRipsParams::default()
            },
        )
        .unwrap();
        assert_eq!(
            degree_rips
                .bifiltration()
                .slice(Bigrade::new(0, 0))
                .unwrap()
                .active_vertices(),
            &[0]
        );
        let module =
            BipersistenceModule::from_degree_rips(&degree_rips, 47, BipersistenceLimits::default())
                .unwrap();
        let empty = module.h1_graph(Bigrade::new(0, 0)).unwrap();
        assert_eq!(empty.len(), 4);
        assert_eq!(empty.num_edges(), 0);
        assert_eq!(
            module
                .h1_graph(Bigrade::new(0, 1))
                .unwrap()
                .edges()
                .collect::<Vec<_>>(),
            vec![(0, 1, 0.0), (0, 2, 0.0), (0, 3, 0.0)]
        );
    }

    #[test]
    fn equal_ranks_with_different_graphs_keep_distinct_spaces() {
        let graph = SparseDistanceMatrix::from_triplets(
            4,
            &[(0, 1, 1.0), (1, 2, 1.0), (2, 3, 1.0), (0, 2, 2.0)],
        )
        .unwrap();
        let degree_rips = DegreeRipsBifiltration::from_graph_on_grid(
            &graph,
            vec![1.0, 2.0],
            vec![0],
            DegreeRipsParams {
                threshold: Some(2.0),
                ..DegreeRipsParams::default()
            },
        )
        .unwrap();
        let module =
            BipersistenceModule::from_degree_rips(&degree_rips, 47, BipersistenceLimits::default())
                .unwrap();
        assert_eq!(module.node(Bigrade::new(0, 0)).unwrap().rank, 0);
        assert_eq!(module.node(Bigrade::new(1, 0)).unwrap().rank, 0);
        assert_ne!(
            module.cohomology_space(Bigrade::new(0, 0)).unwrap().id(),
            module.cohomology_space(Bigrade::new(1, 0)).unwrap().id()
        );
        assert_ne!(
            module
                .h1_graph(Bigrade::new(0, 0))
                .unwrap()
                .edges()
                .collect::<Vec<_>>(),
            module
                .h1_graph(Bigrade::new(1, 0))
                .unwrap()
                .edges()
                .collect::<Vec<_>>()
        );
    }

    #[test]
    fn rectangle_rank_respects_full_region_limits() {
        let grid = cycle_grid(vec![3, 0]);
        let rectangle =
            BipersistenceRectangle::new(Bigrade::new(0, 1), Bigrade::new(2, 1)).unwrap();
        let query = |max_linear_variables, max_linear_terms| {
            let limits = BipersistenceLimits {
                max_linear_variables,
                max_linear_terms,
                ..BipersistenceLimits::default()
            };
            BipersistenceModule::from_degree_rips(&grid, 47, limits)
                .unwrap()
                .rectangle_rank(rectangle)
        };
        // Each of the three comparable pairs contributes two terms to each system.
        assert_eq!(query(3, 12).unwrap(), 1);
        assert!(
            query(3, 11)
                .unwrap_err()
                .to_string()
                .contains("coefficient count")
        );
        assert!(
            query(2, 100)
                .unwrap_err()
                .to_string()
                .contains("direct-sum rank")
        );
    }

    #[test]
    fn constant_rectangle_counts_strict_comparable_pairs_on_both_axes() {
        let grid = cycle_grid(vec![2, 1, 0]);
        let rectangle =
            BipersistenceRectangle::new(Bigrade::new(0, 0), Bigrade::new(2, 2)).unwrap();
        let query = |max_linear_terms| {
            let limits = BipersistenceLimits {
                max_linear_variables: 9,
                max_linear_terms,
                ..BipersistenceLimits::default()
            };
            BipersistenceModule::from_degree_rips(&grid, 47, limits)
                .unwrap()
                .rectangle_rank(rectangle)
        };
        // Each axis has six weakly ordered pairs. Exclude nine diagonal pairs.
        assert_eq!(query(108).unwrap(), 1);
        assert!(
            query(107)
                .unwrap_err()
                .to_string()
                .contains("rectangle coefficient count exceeds the limit 107")
        );
    }

    #[test]
    fn rectangle_rank_agrees_with_constant_cycle() {
        let cycle = SparseDistanceMatrix::from_triplets(
            4,
            &[(0, 1, 1.0), (1, 2, 1.0), (2, 3, 1.0), (0, 3, 1.0)],
        )
        .unwrap();
        let module = module(&cycle, 47);
        let rectangle =
            BipersistenceRectangle::new(Bigrade::new(1, 1), Bigrade::new(1, 3)).unwrap();
        assert_eq!(module.rectangle_rank(rectangle).unwrap(), 1);
        assert_eq!(
            module.rectangle_rank(rectangle).unwrap(),
            module.map_rank(rectangle.lower, rectangle.upper).unwrap()
        );
    }

    #[test]
    fn connected_region_without_extrema_counts_all_strict_comparable_pairs() {
        let grid = cycle_grid(vec![2, 1, 0]);
        let region = BipersistenceRegion::new(vec![
            Bigrade::new(0, 1),
            Bigrade::new(1, 0),
            Bigrade::new(1, 1),
            Bigrade::new(1, 2),
            Bigrade::new(2, 1),
        ])
        .unwrap();
        let module = |max_linear_variables, max_linear_terms| {
            let limits = BipersistenceLimits {
                max_linear_variables,
                max_linear_terms,
                ..BipersistenceLimits::default()
            };
            BipersistenceModule::from_degree_rips(&grid, 47, limits).unwrap()
        };
        // The five grades have eight strict comparable pairs and four covers.
        assert_eq!(module(5, 32).region_rank(&region).unwrap(), 1);
        assert!(
            module(5, 31)
                .region_rank(&region)
                .unwrap_err()
                .to_string()
                .contains("rectangle coefficient count exceeds the limit 31")
        );
        assert!(
            module(4, 0)
                .region_rank(&region)
                .unwrap_err()
                .to_string()
                .contains("region direct-sum rank exceeds the limit 4")
        );
        let disconnected =
            BipersistenceRegion::new(vec![Bigrade::new(0, 1), Bigrade::new(1, 0)]).unwrap();
        assert!(
            module(0, 0)
                .region_rank(&disconnected)
                .unwrap_err()
                .to_string()
                .contains("connected comparability graph")
        );
    }

    #[test]
    fn zero_rank_constant_queries_accept_zero_caps() {
        let grid = cycle_grid(vec![3, 0]);
        let limits = BipersistenceLimits {
            max_linear_variables: 0,
            max_linear_terms: 0,
            ..BipersistenceLimits::default()
        };
        let module = BipersistenceModule::from_degree_rips(&grid, 47, limits).unwrap();
        let lower = Bigrade::new(0, 0);
        let upper = Bigrade::new(2, 0);
        let rectangle = BipersistenceRectangle::new(lower, upper).unwrap();
        let region = BipersistenceRegion::new(vec![lower, upper]).unwrap();
        assert_eq!(module.rectangle_rank(rectangle).unwrap(), 0);
        assert_eq!(module.region_rank(&region).unwrap(), 0);
    }

    #[test]
    fn a_zero_rank_map_with_a_positive_rank_endpoint_still_costs_terms() {
        let grid = cycle_grid(vec![3, 0]);
        let mut limits = BipersistenceLimits {
            max_linear_variables: 1,
            max_linear_terms: 0,
            ..BipersistenceLimits::default()
        };
        let module = BipersistenceModule::from_degree_rips(&grid, 47, limits).unwrap();
        let lower = Bigrade::new(0, 0);
        let upper = Bigrade::new(0, 1);
        let singleton = BipersistenceRegion::new(vec![upper]).unwrap();
        let region = BipersistenceRegion::new(vec![lower, upper]).unwrap();
        assert_eq!(module.region_rank(&singleton).unwrap(), 1);
        assert!(
            module
                .region_rank(&region)
                .unwrap_err()
                .to_string()
                .contains("rectangle coefficient count exceeds the limit 0")
        );
        limits.max_linear_terms = 1;
        let module = BipersistenceModule::from_degree_rips(&grid, 47, limits).unwrap();
        assert_eq!(module.region_rank(&region).unwrap(), 0);
    }

    #[test]
    fn class_atlas_finds_unique_and_absent_extensions() {
        let module = module(&square_with_diagonals(), 47);
        let atlas = module
            .class_atlas(
                Bigrade::new(1, 1),
                &[BipersistenceTerm {
                    basis_index: 0,
                    coefficient: 1,
                }],
            )
            .unwrap();
        assert_eq!(atlas.extensions[0].kind, ClassExtensionKind::Unique);
        assert!(
            atlas
                .extensions
                .iter()
                .any(|extension| extension.kind == ClassExtensionKind::NoExtension)
        );
    }

    #[test]
    fn class_atlas_reports_ambiguous_extensions() {
        use crate::{BipersistenceArtifact, BipersistenceArtifactLimits};

        let graph = SparseDistanceMatrix::from_triplets(
            7,
            &[
                (0, 1, 1.0),
                (1, 2, 1.0),
                (2, 3, 1.0),
                (0, 3, 1.0),
                (0, 4, 2.0),
                (4, 5, 2.0),
                (5, 6, 2.0),
                (0, 6, 2.0),
            ],
        )
        .unwrap();
        let grid = DegreeRipsBifiltration::from_graph_on_grid(
            &graph,
            vec![1.0, 2.0, 3.0],
            vec![3, 2, 1, 0],
            DegreeRipsParams::default(),
        )
        .unwrap();
        let limits = BipersistenceArtifactLimits::default();
        let (mut artifact, module) = BipersistenceArtifact::build(&grid, 47, limits).unwrap();
        let atlas = module
            .class_atlas(
                Bigrade::new(0, 1),
                &[BipersistenceTerm {
                    basis_index: 0,
                    coefficient: 7,
                }],
            )
            .unwrap();
        assert_eq!(atlas.extensions.len(), 9);
        let extension = &atlas.extensions[3];
        assert_eq!(extension.kind, ClassExtensionKind::Ambiguous);
        assert!(!extension.class.is_empty());
        assert_eq!(extension.ambiguity.len(), 1);
        for (i, repeated) in atlas.extensions[3..].iter().enumerate() {
            assert_eq!(repeated.grade, Bigrade::new(1 + i / 3, 1 + i % 3));
            assert_eq!(repeated.class, extension.class);
            assert_eq!(repeated.ambiguity, extension.ambiguity);
        }
        assert_eq!(atlas.regions.len(), 2);
        assert_eq!(atlas.regions[1].grades.len(), 6);
        artifact
            .record_class_atlas(&module, &atlas, limits)
            .unwrap();
        let bytes = artifact.encode(limits).unwrap();
        let decoded = BipersistenceArtifact::decode(&bytes, limits).unwrap();
        assert_eq!(decoded.class_atlases(), &[atlas]);
        #[cfg(holos_repository_tests)]
        {
            use holos_tda_check::{BipersistenceProofLimits, verify_bipersistence};

            let checked =
                verify_bipersistence(&bytes, BipersistenceProofLimits::default()).unwrap();
            assert_eq!(checked.class_atlases, 1);
        }
    }

    #[test]
    fn circular_family_covers_unique_cycle_extensions() {
        let cycle = SparseDistanceMatrix::from_triplets(
            4,
            &[(0, 1, 1.0), (1, 2, 1.0), (2, 3, 1.0), (0, 3, 1.0)],
        )
        .unwrap();
        let module = module(&cycle, 47);
        let atlas = module
            .class_atlas(
                Bigrade::new(1, 1),
                &[BipersistenceTerm {
                    basis_index: 0,
                    coefficient: 1,
                }],
            )
            .unwrap();
        let family = module
            .circular_coordinate_family(&atlas, CircularCoordinateParams::default())
            .unwrap();
        assert!(family.entries.iter().all(|entry| {
            matches!(
                (entry.extension, &entry.status),
                (
                    ClassExtensionKind::Unique,
                    CircularCoordinateFamilyStatus::Success(_)
                ) | (
                    ClassExtensionKind::Ambiguous | ClassExtensionKind::NoExtension,
                    CircularCoordinateFamilyStatus::NotAttempted,
                )
            )
        }));

        let scaled = module
            .class_atlas(
                Bigrade::new(1, 1),
                &[BipersistenceTerm {
                    basis_index: 0,
                    coefficient: 2,
                }],
            )
            .unwrap();
        let scaled_family = module
            .circular_coordinate_family(&scaled, CircularCoordinateParams::default())
            .unwrap();
        assert!(
            scaled_family
                .entries
                .iter()
                .any(|entry| matches!(&entry.status, CircularCoordinateFamilyStatus::Success(_)))
        );
    }

    #[test]
    fn generalized_rank_matches_map_rank_on_two_node_rectangles() {
        let module = module(&square_with_diagonals(), 47);
        for map in module.cover_maps() {
            let rectangle = BipersistenceRectangle::new(map.lower_grade, map.upper_grade).unwrap();
            assert_eq!(module.rectangle_rank(rectangle).unwrap(), map.rank);
        }
    }
}
