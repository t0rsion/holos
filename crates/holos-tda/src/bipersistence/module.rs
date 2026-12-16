//! Construction and accessors for finite bipersistence modules.

use std::collections::BTreeMap;
use std::sync::Arc;

use crate::bifiltration::{
    DegreeRipsBifiltration, MulticriticalBifiltration, MulticriticalSimplex,
};
use crate::cohomology::{CohomologySpace, cohomology_space, restriction_columns};
use crate::linear::{SparseVector, row_rank};
use crate::{Error, Result, SparseDistanceMatrix};

use super::linear::{LinearMap, public_terms, validate_terms};
use super::{
    Bigrade, BipersistenceLimits, BipersistenceMap, BipersistenceMapColumn, BipersistenceNode,
};

type StateMaps = BTreeMap<(usize, usize), usize>;

/// Exact finite `H¹` module of a degree-Rips bifiltration.
///
/// Cover maps are cohomology restrictions. Their ranks equal the ranks of the
/// dual homology inclusion maps over the same field.
#[derive(Debug, Clone)]
pub struct BipersistenceModule {
    degree_rips: DegreeRipsBifiltration,
    pub(super) modulus: u32,
    scales: Vec<f64>,
    grid: Arc<NodeGrid>,
    cover_maps: Vec<BipersistenceMap>,
    state_maps: Arc<StateMaps>,
    pub(super) limits: BipersistenceLimits,
}

impl BipersistenceModule {
    /// Construct the complete finite `H¹` module on a degree-Rips grid.
    ///
    /// Construction checks every cover restriction and every commutative
    /// square. The degree-Rips input must include homology dimension one.
    pub fn from_degree_rips(
        degree_rips: &DegreeRipsBifiltration,
        modulus: u32,
        limits: BipersistenceLimits,
    ) -> Result<Self> {
        validate_h1_dimension(degree_rips)?;
        let bifiltration = degree_rips.bifiltration();
        let scales = bifiltration.scales().collect::<Vec<_>>();
        let (node_count, cover_count) =
            Self::grid_sizes(scales.len(), bifiltration.minimum_degrees().len())?;
        limits.check_grid(node_count, cover_count)?;
        let grid = build_nodes(bifiltration, modulus, limits, node_count)?;

        let mut module = Self {
            degree_rips: degree_rips.clone(),
            modulus,
            scales,
            grid: Arc::new(grid),
            cover_maps: Vec::with_capacity(cover_count),
            state_maps: Arc::default(),
            limits,
        };
        let state_maps = module.populate_covers()?;
        module.validate_map_terms()?;
        module.check_squares()?;
        module.state_maps = Arc::new(state_maps);
        Ok(module)
    }

    pub(crate) fn grid_sizes(scales: usize, densities: usize) -> Result<(usize, usize)> {
        let nodes = scales
            .checked_mul(densities)
            .ok_or_else(|| Error::InvalidInput("bipersistence grid size overflows".into()))?;
        // Each row and column has one fewer cover than nodes.
        let horizontal = nodes.saturating_sub(densities);
        let vertical = nodes.saturating_sub(scales);
        let covers = horizontal
            .checked_add(vertical)
            .ok_or_else(|| Error::InvalidInput("bipersistence cover count overflows".into()))?;
        Ok((nodes, covers))
    }

    /// Prime coefficient modulus.
    pub fn modulus(&self) -> u32 {
        self.modulus
    }

    /// Scale values in strict ascending order.
    pub fn scales(&self) -> &[f64] {
        &self.scales
    }

    /// Minimum degrees in strict descending order.
    pub fn minimum_degrees(&self) -> &[usize] {
        self.degree_rips.bifiltration().minimum_degrees()
    }

    /// Nodes in scale-major, then density-major order.
    pub fn nodes(&self) -> &[BipersistenceNode] {
        &self.grid.nodes
    }

    /// Checked horizontal and vertical cover maps.
    pub fn cover_maps(&self) -> &[BipersistenceMap] {
        &self.cover_maps
    }

    /// Source degree-Rips bifiltration.
    pub fn degree_rips(&self) -> &DegreeRipsBifiltration {
        &self.degree_rips
    }

    /// Return one module node.
    pub fn node(&self, grade: Bigrade) -> Result<&BipersistenceNode> {
        self.validate_grade(grade)?;
        Ok(&self.grid.nodes[self.node_index(grade)])
    }

    /// Return the zero-weight graph used for `H¹` at one grid node.
    ///
    /// The graph retains inactive vertices as isolated labels. It represents
    /// positive-dimensional flag cohomology, not `H⁰` of the degree-Rips
    /// slice.
    pub fn h1_graph(&self, grade: Bigrade) -> Result<&SparseDistanceMatrix> {
        self.validate_grade(grade)?;
        Ok(&self.grid.states[self.space_position(grade)].graph)
    }

    /// Return the canonical `H¹` space at one grid node.
    pub fn cohomology_space(&self, grade: Bigrade) -> Result<&CohomologySpace> {
        self.validate_grade(grade)?;
        Ok(&self.grid.states[self.space_position(grade)].space)
    }

    /// Return one checked cover map.
    pub fn cover_map(&self, lower: Bigrade, upper: Bigrade) -> Result<&BipersistenceMap> {
        // At each lower grade, the scale cover precedes the density cover.
        self.cover_maps
            .binary_search_by_key(&(lower, std::cmp::Reverse(upper)), |map| {
                (map.lower_grade, std::cmp::Reverse(map.upper_grade))
            })
            .map(|index| &self.cover_maps[index])
            .map_err(|_| {
                Error::InvalidInput("the requested grades do not form a grid cover".into())
            })
    }

    pub(super) fn scale_count(&self) -> usize {
        self.scales.len()
    }

    pub(super) fn density_count(&self) -> usize {
        self.minimum_degrees().len()
    }

    pub(super) fn space_position(&self, grade: Bigrade) -> usize {
        self.grid.positions[self.node_index(grade)]
    }

    fn node_index(&self, grade: Bigrade) -> usize {
        grade.scale() * self.density_count() + grade.density()
    }

    pub(super) fn validate_grade(&self, grade: Bigrade) -> Result<()> {
        if grade.scale() >= self.scale_count() || grade.density() >= self.density_count() {
            return Err(Error::InvalidInput(
                "bipersistence grade is outside the finite parameter grid".into(),
            ));
        }
        Ok(())
    }

    pub(super) fn validate_comparable(&self, lower: Bigrade, upper: Bigrade) -> Result<()> {
        self.validate_grade(lower)?;
        self.validate_grade(upper)?;
        if !lower.precedes(upper) {
            return Err(Error::InvalidInput(
                "bipersistence map grades are not comparable".into(),
            ));
        }
        Ok(())
    }

    /// The caller has checked both grades. Interned graphs have fixed bases,
    /// so any checked restriction between them has the same columns.
    pub(super) fn state_map(&self, lower: Bigrade, upper: Bigrade) -> Option<&BipersistenceMap> {
        let key = (self.space_position(upper), self.space_position(lower));
        self.state_maps.get(&key).map(|&i| &self.cover_maps[i])
    }

    fn push_cover(
        &mut self,
        lower: Bigrade,
        upper: Bigrade,
        map_cache: &mut StateMaps,
    ) -> Result<()> {
        let key = (self.space_position(upper), self.space_position(lower));
        let map = if let Some(&position) = map_cache.get(&key) {
            BipersistenceMap {
                lower_grade: lower,
                upper_grade: upper,
                ..self.cover_maps[position].clone()
            }
        } else {
            let source = &self.grid.states[key.0];
            let target = &self.grid.states[key.1];
            let columns =
                restriction_columns(&source.graph, &source.space, &target.graph, &target.space)?;
            let map = self.public_map(lower, upper, columns);
            self.check_cover(&map)?;
            map_cache.insert(key, self.cover_maps.len());
            map
        };
        self.cover_maps.push(map);
        Ok(())
    }

    fn check_cover(&self, map: &BipersistenceMap) -> Result<()> {
        let target_rank = self.node(map.lower_grade)?.rank;
        if map.columns.len() != self.node(map.upper_grade)?.rank {
            return Err(Error::InvalidInput(
                "bipersistence map has the wrong source rank".into(),
            ));
        }
        for (source, column) in map.columns.iter().enumerate() {
            if column.source_basis_index != source {
                return Err(Error::InvalidInput(
                    "bipersistence map columns are not canonical".into(),
                ));
            }
            validate_terms(
                &column.image,
                target_rank,
                self.modulus,
                "bipersistence map image is not canonical",
            )?;
        }
        Ok(())
    }

    pub(super) fn public_map(
        &self,
        lower: Bigrade,
        upper: Bigrade,
        vectors: Vec<SparseVector>,
    ) -> BipersistenceMap {
        let columns = vectors
            .iter()
            .enumerate()
            .map(|(source_basis_index, image)| BipersistenceMapColumn {
                source_basis_index,
                image: public_terms(image),
            })
            .collect();
        BipersistenceMap {
            lower_grade: lower,
            upper_grade: upper,
            source_space: self.grid.nodes[self.node_index(upper)].space,
            target_space: self.grid.nodes[self.node_index(lower)].space,
            rank: row_rank(vectors, u64::from(self.modulus)),
            columns,
        }
    }

    pub(super) fn apply_cover(
        &self,
        lower: Bigrade,
        upper: Bigrade,
        linear: &mut LinearMap,
    ) -> Result<()> {
        let cover = self.cover_map(lower, upper)?;
        let target_rank = self.grid.nodes[self.node_index(lower)].rank;
        linear.apply_cover(cover, target_rank, self.modulus)
    }

    fn check_squares(&self) -> Result<()> {
        for scale in 0..self.scale_count().saturating_sub(1) {
            for density in 0..self.density_count().saturating_sub(1) {
                let lower = Bigrade::new(scale, density);
                let upper = Bigrade::new(scale + 1, density + 1);
                let scale_first = self.linear_map(lower, upper)?;
                let middle = Bigrade::new(scale + 1, density);
                let mut density_first = self.linear_map(middle, upper)?;
                self.apply_cover(lower, middle, &mut density_first)?;
                if scale_first != density_first {
                    return Err(Error::InvalidInput(format!(
                        "bipersistence square at ({scale}, {density}) does not commute"
                    )));
                }
            }
        }
        Ok(())
    }
}

fn validate_h1_dimension(degree_rips: &DegreeRipsBifiltration) -> Result<()> {
    if degree_rips.max_homology_dimension() < 1 {
        return Err(Error::InvalidInput(
            "an H1 bipersistence module needs degree-Rips dimension one".into(),
        ));
    }
    Ok(())
}

impl BipersistenceLimits {
    pub(crate) fn check_grid(&self, nodes: usize, covers: usize) -> Result<()> {
        if nodes > self.max_nodes {
            return Err(Error::InvalidInput(format!(
                "bipersistence node count exceeds the limit {}",
                self.max_nodes
            )));
        }
        if covers > self.max_cover_maps {
            return Err(Error::InvalidInput(format!(
                "bipersistence cover count exceeds the limit {}",
                self.max_cover_maps
            )));
        }
        Ok(())
    }
}

fn build_nodes(
    bifiltration: &MulticriticalBifiltration,
    modulus: u32,
    limits: BipersistenceLimits,
    node_count: usize,
) -> Result<NodeGrid> {
    let mut built = NodeGrid {
        nodes: Vec::with_capacity(node_count),
        positions: Vec::with_capacity(node_count),
        states: Vec::new(),
    };
    // Fixed vertex labels and weights make the edge positions an exact key.
    let edges = bifiltration
        .simplices()
        .get(1)
        .map_or(&[][..], Vec::as_slice);
    let vertex_count = bifiltration.vertex_count();
    let density_count = bifiltration.minimum_degrees().len();
    let mut graph_positions = BTreeMap::new();
    let mut active = Vec::new();
    let mut total_rank = 0usize;
    for scale in 0..bifiltration.scales().len() {
        let births = edge_births_at_scale(edges, scale, density_count);
        active.clear();
        let mut space_position = 0;
        for (density, added) in births.into_iter().enumerate() {
            if density == 0 || !added.is_empty() {
                active.extend(added);
                active.sort_unstable();
                space_position = if let Some(&position) = graph_positions.get(&active) {
                    position
                } else {
                    let triplets: Vec<_> = active
                        .iter()
                        .map(|&position| edges[position].vertices())
                        .map(|edge| (edge[0], edge[1], 0.0))
                        .collect();
                    let graph = SparseDistanceMatrix::from_triplets(vertex_count, &triplets)?;
                    let space = cohomology_space(&graph, 1, 0.0, modulus, limits.cohomology)?;
                    let position = built.states.len();
                    graph_positions.insert(active.clone(), position);
                    built.states.push(NodeState { graph, space });
                    position
                };
            }
            let space = &built.states[space_position].space;
            total_rank = total_rank
                .checked_add(space.rank())
                .ok_or_else(|| Error::InvalidInput("bipersistence total rank overflows".into()))?;
            if total_rank > limits.max_total_rank {
                return Err(Error::InvalidInput(format!(
                    "bipersistence total rank exceeds the limit {}",
                    limits.max_total_rank
                )));
            }
            built.nodes.push(BipersistenceNode {
                grade: Bigrade::new(scale, density),
                space: space.id(),
                rank: space.rank(),
            });
            built.positions.push(space_position);
        }
    }
    Ok(built)
}

fn edge_births_at_scale(
    edges: &[MulticriticalSimplex],
    scale: usize,
    density_count: usize,
) -> Vec<Vec<usize>> {
    let mut births = vec![Vec::new(); density_count];
    for (position, edge) in edges.iter().enumerate() {
        let grades = edge.births().grades();
        let end = grades.partition_point(|birth| birth.scale() <= scale);
        // The last eligible birth has the smallest density index.
        if let Some(birth) = grades[..end].last() {
            births[birth.density()].push(position);
        }
    }
    births
}

#[derive(Debug)]
struct NodeGrid {
    nodes: Vec<BipersistenceNode>,
    positions: Vec<usize>,
    states: Vec<NodeState>,
}

#[derive(Debug)]
struct NodeState {
    graph: SparseDistanceMatrix,
    space: CohomologySpace,
}

impl BipersistenceModule {
    fn populate_covers(&mut self) -> Result<StateMaps> {
        let mut map_cache = BTreeMap::new();
        for scale in 0..self.scale_count() {
            for density in 0..self.density_count() {
                let lower = Bigrade::new(scale, density);
                if scale + 1 < self.scale_count() {
                    self.push_cover(lower, Bigrade::new(scale + 1, density), &mut map_cache)?;
                }
                if density + 1 < self.density_count() {
                    self.push_cover(lower, Bigrade::new(scale, density + 1), &mut map_cache)?;
                }
            }
        }
        Ok(map_cache)
    }

    fn validate_map_terms(&self) -> Result<()> {
        let map_terms = self
            .cover_maps
            .iter()
            .flat_map(|map| &map.columns)
            .map(|column| column.image.len())
            .try_fold(0usize, |total, count| total.checked_add(count))
            .ok_or_else(|| Error::InvalidInput("bipersistence map term count overflows".into()))?;
        if map_terms > self.limits.max_map_terms {
            return Err(Error::InvalidInput(format!(
                "bipersistence map term count exceeds the limit {}",
                self.limits.max_map_terms
            )));
        }
        Ok(())
    }
}
