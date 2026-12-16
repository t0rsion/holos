//! Exact degree-Rips construction on a finite parameter grid.

use crate::filtration::{
    FilteredSimplex, FilteredSimplicialComplex, FlagComplexParams, ScalarGrade,
};
use crate::{Error, Result, SparseDistanceMatrix};

use super::{
    BifiltrationLimits, Bigrade, BirthAntichain, MulticriticalBifiltration, MulticriticalSimplex,
};

/// Choices for exact degree-Rips construction.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DegreeRipsParams {
    /// Highest requested homology dimension.
    ///
    /// The constructor materializes one additional simplex dimension.
    pub max_homology_dimension: usize,
    /// Largest included edge weight. With `None`, the critical grid includes
    /// every listed edge. A supplied grid uses its last scale as the threshold.
    pub threshold: Option<f64>,
    /// Grid, birth, and simplex limits.
    pub limits: BifiltrationLimits,
}

impl Default for DegreeRipsParams {
    fn default() -> Self {
        Self {
            max_homology_dimension: 1,
            threshold: None,
            limits: BifiltrationLimits::default(),
        }
    }
}

/// Exact multicritical degree-Rips bifiltration of a listed graph.
#[derive(Debug, Clone)]
pub struct DegreeRipsBifiltration {
    source: SparseDistanceMatrix,
    threshold: f64,
    max_homology_dimension: usize,
    bifiltration: MulticriticalBifiltration,
}

pub(crate) struct DegreeRipsGrid<'a> {
    input: &'a SparseDistanceMatrix,
    params: DegreeRipsParams,
    scales: Vec<f64>,
    scale_bits: Vec<u64>,
    minimum_degrees: Vec<usize>,
}

impl DegreeRipsGrid<'_> {
    #[cfg(feature = "cli")]
    pub(crate) fn axes(&self) -> (impl ExactSizeIterator<Item = f64> + '_, &[usize]) {
        let scales = self.scale_bits.iter().copied().map(f64::from_bits);
        (scales, &self.minimum_degrees)
    }
}

impl DegreeRipsBifiltration {
    /// Construct degree-Rips from finite non-negative listed edge weights.
    ///
    /// At `(r, k)`, the value is the flag complex of the threshold graph at
    /// `r`, restricted to vertices whose degree in that threshold graph is at
    /// least `k`.
    pub fn from_graph(input: &SparseDistanceMatrix, params: DegreeRipsParams) -> Result<Self> {
        Self::from_grid(Self::critical_grid(input, params)?)
    }

    pub(crate) fn critical_grid(
        input: &SparseDistanceMatrix,
        params: DegreeRipsParams,
    ) -> Result<DegreeRipsGrid<'_>> {
        let threshold = validate_degree_rips_params(input, params)?;
        let scales = degree_rips_scales(input, threshold, params.limits)?;
        let minimum_degrees = degree_levels(input.len());
        Self::validate_grid(input, scales, minimum_degrees, params)
    }

    /// Construct degree-Rips on one declared finite parameter grid.
    ///
    /// `scales` must increase strictly. Its last value is the graph threshold.
    /// `minimum_degrees` must decrease strictly and end at zero. Each stored
    /// slice is exact at its declared parameters. The grid can omit critical
    /// values between adjacent entries.
    pub fn from_graph_on_grid(
        input: &SparseDistanceMatrix,
        scales: Vec<f64>,
        minimum_degrees: Vec<usize>,
        params: DegreeRipsParams,
    ) -> Result<Self> {
        Self::from_grid(Self::declared_grid(input, scales, minimum_degrees, params)?)
    }

    pub(crate) fn declared_grid(
        input: &SparseDistanceMatrix,
        scales: Vec<f64>,
        minimum_degrees: Vec<usize>,
        params: DegreeRipsParams,
    ) -> Result<DegreeRipsGrid<'_>> {
        let Some(&threshold) = scales.last() else {
            return Err(Error::InvalidInput(
                "a degree-Rips grid needs at least one scale".into(),
            ));
        };
        validate_degree_rips_params(input, params)?;
        if params.threshold.is_some_and(|value| value != threshold) {
            return Err(Error::InvalidInput(
                "a degree-Rips grid threshold must equal its last scale".into(),
            ));
        }
        if minimum_degrees.last().copied() != Some(0) {
            return Err(Error::InvalidInput(
                "a degree-Rips grid must include minimum degree zero".into(),
            ));
        }
        Self::validate_grid(input, scales, minimum_degrees, params)
    }

    fn validate_grid(
        input: &SparseDistanceMatrix,
        scales: Vec<f64>,
        minimum_degrees: Vec<usize>,
        params: DegreeRipsParams,
    ) -> Result<DegreeRipsGrid<'_>> {
        let scale_bits =
            super::validate_axes(input.len(), &scales, &minimum_degrees, params.limits)?;
        Ok(DegreeRipsGrid {
            input,
            params,
            scales,
            scale_bits,
            minimum_degrees,
        })
    }

    pub(crate) fn from_grid(grid: DegreeRipsGrid<'_>) -> Result<Self> {
        let DegreeRipsGrid {
            input,
            params,
            scales,
            scale_bits,
            minimum_degrees,
        } = grid;
        let threshold = f64::from_bits(*scale_bits.last().expect("a validated grid has a scale"));
        let degrees = degree_events(input, &scales);
        let labels = (0..input.len()).collect::<Vec<_>>();
        let max_simplex_dimension = params
            .max_homology_dimension
            .checked_add(1)
            .ok_or_else(|| Error::InvalidInput("degree-Rips dimension overflows".into()))?;
        let flag = FilteredSimplicialComplex::from_flag_graph(
            input,
            &labels,
            FlagComplexParams {
                max_dimension: max_simplex_dimension,
                threshold: Some(threshold),
                limits: params.limits.complex,
            },
        )
        .map_err(|error| Error::InvalidInput(error.to_string()))?;
        let simplices = flag
            .simplices()
            .iter()
            .map(|dimension| {
                dimension
                    .iter()
                    .map(|simplex| {
                        let births =
                            degree_rips_births(simplex, &scales, &degrees, &minimum_degrees)?;
                        Ok(MulticriticalSimplex::new(
                            simplex.vertices().to_vec(),
                            births,
                        ))
                    })
                    .collect::<Result<Vec<_>>>()
            })
            .collect::<Result<Vec<_>>>()?;
        let bifiltration = MulticriticalBifiltration::from_axes(
            input.len(),
            scale_bits,
            minimum_degrees,
            simplices,
            params.limits,
        )?;
        Ok(Self {
            source: input.clone(),
            threshold,
            max_homology_dimension: params.max_homology_dimension,
            bifiltration,
        })
    }

    /// Original listed weighted graph.
    pub fn source(&self) -> &SparseDistanceMatrix {
        &self.source
    }

    /// Largest included edge weight.
    pub fn threshold(&self) -> f64 {
        self.threshold
    }

    /// Highest requested homology dimension.
    pub fn max_homology_dimension(&self) -> usize {
        self.max_homology_dimension
    }

    /// Native antichain representation.
    pub fn bifiltration(&self) -> &MulticriticalBifiltration {
        &self.bifiltration
    }
}

fn validate_degree_rips_params(
    input: &SparseDistanceMatrix,
    params: DegreeRipsParams,
) -> Result<f64> {
    let threshold = params
        .threshold
        .unwrap_or_else(|| input.edges().map(|edge| edge.2).fold(0.0f64, f64::max));
    if !threshold.is_finite() || threshold < 0.0 {
        return Err(Error::InvalidInput(
            "degree-Rips threshold must be finite and non-negative".into(),
        ));
    }
    if input.len() > params.limits.complex.max_vertices {
        return Err(Error::InvalidInput(
            "degree-Rips vertex count exceeds its limit".into(),
        ));
    }
    Ok(threshold)
}

fn degree_rips_scales(
    input: &SparseDistanceMatrix,
    threshold: f64,
    limits: BifiltrationLimits,
) -> Result<Vec<f64>> {
    let mut bits = input
        .edges()
        .filter(|edge| edge.2 <= threshold)
        .map(|edge| {
            let value = if edge.2 == 0.0 { 0.0 } else { edge.2 };
            value.to_bits()
        })
        .collect::<Vec<_>>();
    bits.push(0.0f64.to_bits());
    bits.sort_unstable_by(|left, right| f64::from_bits(*left).total_cmp(&f64::from_bits(*right)));
    bits.dedup();
    if bits.len() > limits.max_scales {
        return Err(Error::InvalidInput(
            "degree-Rips scale count exceeds its limit".into(),
        ));
    }
    Ok(bits.into_iter().map(f64::from_bits).collect())
}

fn degree_levels(vertex_count: usize) -> Vec<usize> {
    (0..=vertex_count.saturating_sub(1)).rev().collect()
}

// The kth incident edge gives the first scale at which a vertex has degree k.
fn degree_events(input: &SparseDistanceMatrix, scales: &[f64]) -> Vec<Vec<usize>> {
    let mut events = vec![Vec::new(); input.len()];
    for (u, v, weight) in input.edges() {
        let scale = scales.partition_point(|&value| value < weight);
        if scale < scales.len() {
            events[u].push(scale);
            events[v].push(scale);
        }
    }
    for row in &mut events {
        row.sort_unstable();
    }
    events
}

fn degree_rips_births(
    simplex: &FilteredSimplex<ScalarGrade>,
    scales: &[f64],
    events: &[Vec<usize>],
    minimum_degrees: &[usize],
) -> Result<BirthAntichain> {
    let mut scale = scales.partition_point(|&value| value < simplex.grade().value());
    let rows = simplex.vertices().iter().map(|&vertex| &events[vertex]);
    let mut grades = Vec::new();
    while scale < scales.len() {
        let degree = rows
            .clone()
            .map(|row| row.partition_point(|&event| event <= scale))
            .min()
            .expect("a simplex has at least one vertex");
        let density = minimum_degrees.partition_point(|&required| required > degree);
        grades.push(Bigrade::new(scale, density));
        if density == 0 {
            break;
        }
        // A new minimal birth needs every vertex to meet the next stricter cutoff.
        let next = minimum_degrees[density - 1] - 1;
        scale = rows
            .clone()
            .map(|row| row.get(next).copied().unwrap_or(scales.len()))
            .max()
            .expect("a simplex has at least one vertex");
    }
    BirthAntichain::new(grades)
}
