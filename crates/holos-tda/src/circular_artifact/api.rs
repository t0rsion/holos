//! Circular artifact construction and semantic validation.

use crate::circular::{
    active_edges, checked_class, checked_harmonic_edges, continuation_topology, continue_with_space,
};
use crate::{
    CircularClassTerm, CircularCoordinate, CircularCoordinateContinuation,
    CircularCoordinateParams, CohomologyContinuationKind, CohomologyLimits, Error, Result,
    SparseDistanceMatrix, cohomology_space,
};

use super::{
    ArtifactContinuation, ArtifactState, CircularArtifactSummary, CircularCoordinateArtifact,
};

impl CircularCoordinateArtifact {
    /// Bind one coordinate to its active flag graph.
    pub fn from_coordinate(
        graph: &SparseDistanceMatrix,
        coordinate: &CircularCoordinate,
    ) -> Result<Self> {
        let space = cohomology_space(
            graph,
            1,
            coordinate.scale,
            coordinate.modulus,
            CohomologyLimits::default(),
        )?;
        checked_class(&space, coordinate)?;
        let state = artifact_state(graph, coordinate.scale, Some(coordinate))?;
        Ok(Self {
            modulus: coordinate.modulus,
            scale: coordinate.scale,
            tolerance: coordinate.tolerance,
            states: vec![state],
            continuation: None,
        })
    }

    /// Continue a circular coordinate and bind the result to both active graphs.
    ///
    /// This computes the relation once. To check a saved continuation, use
    /// [`Self::from_continuation`].
    pub fn build_continuation(
        old_graph: &SparseDistanceMatrix,
        old_coordinate: &CircularCoordinate,
        new_graph: &SparseDistanceMatrix,
        params: CircularCoordinateParams,
    ) -> Result<(Self, CircularCoordinateContinuation)> {
        let (new_space, continuation) =
            continue_with_space(old_graph, old_coordinate, new_graph, params)?;
        let artifact = Self::bind_continuation(
            old_graph,
            old_coordinate,
            new_graph,
            &continuation,
            &new_space,
        )?;
        Ok((artifact, continuation))
    }

    /// Bind a continuation to its old and new active graphs.
    ///
    /// The supplied topology must match the recomputed canonical solution
    /// and ambiguity basis, including the selected old class.
    pub fn from_continuation(
        old_graph: &SparseDistanceMatrix,
        old_coordinate: &CircularCoordinate,
        new_graph: &SparseDistanceMatrix,
        continuation: &CircularCoordinateContinuation,
        limits: CohomologyLimits,
    ) -> Result<Self> {
        let (new_space, topology) =
            continuation_topology(old_graph, old_coordinate, new_graph, limits)?;
        if continuation.topology != topology {
            return Err(Error::InvalidInput(
                "circular artifact continuation differs from the exact relation".into(),
            ));
        }
        Self::bind_continuation(
            old_graph,
            old_coordinate,
            new_graph,
            continuation,
            &new_space,
        )
    }

    fn bind_continuation(
        old_graph: &SparseDistanceMatrix,
        old_coordinate: &CircularCoordinate,
        new_graph: &SparseDistanceMatrix,
        continuation: &CircularCoordinateContinuation,
        new_space: &crate::CohomologySpace,
    ) -> Result<Self> {
        let (target, ambiguity) = continuation_terms(new_space, continuation)?;
        validate_new_state(continuation, old_coordinate, &target, new_space)?;
        let old_state = artifact_state(old_graph, old_coordinate.scale, Some(old_coordinate))?;
        let new_state = artifact_state(
            new_graph,
            old_coordinate.scale,
            continuation.coordinate.as_ref(),
        )?;
        Ok(Self {
            modulus: old_coordinate.modulus,
            scale: old_coordinate.scale,
            tolerance: old_coordinate.tolerance,
            states: vec![old_state, new_state],
            continuation: Some(ArtifactContinuation {
                kind: continuation.topology.kind,
                target,
                ambiguity,
            }),
        })
    }

    /// Structural counts without encoding the artifact.
    pub fn summary(&self) -> CircularArtifactSummary {
        CircularArtifactSummary {
            states: self.states.len(),
            coordinates: self
                .states
                .iter()
                .filter(|state| state.coordinate.is_some())
                .count(),
            edges: self.states.iter().map(|state| state.edges.len()).sum(),
            continuation: self.continuation.is_some(),
        }
    }
}

fn artifact_state(
    graph: &SparseDistanceMatrix,
    scale: f64,
    coordinate: Option<&CircularCoordinate>,
) -> Result<ArtifactState> {
    let edges = match coordinate {
        Some(coordinate) => checked_harmonic_edges(graph, coordinate)?,
        None => active_edges(graph, scale),
    };
    Ok(ArtifactState {
        vertex_count: graph.len(),
        edges,
        coordinate: coordinate.cloned(),
    })
}

fn continuation_terms(
    new_space: &crate::CohomologySpace,
    continuation: &CircularCoordinateContinuation,
) -> Result<(Vec<CircularClassTerm>, Vec<Vec<CircularClassTerm>>)> {
    let positions = crate::cohomology::basis_positions(new_space);
    let convert = |terms: &[crate::CohomologyRelationTerm]| {
        terms
            .iter()
            .map(|term| continuation_term(&positions, term))
            .collect::<Result<Vec<_>>>()
    };
    let target = convert(&continuation.topology.new)?;
    let ambiguity = continuation
        .topology
        .ambiguity
        .iter()
        .map(|row| convert(row))
        .collect::<Result<Vec<_>>>()?;
    Ok((target, ambiguity))
}

fn continuation_term(
    positions: &std::collections::BTreeMap<crate::CohomologyClassId, usize>,
    term: &crate::CohomologyRelationTerm,
) -> Result<CircularClassTerm> {
    positions
        .get(&term.class)
        .copied()
        .map(|basis_index| CircularClassTerm {
            basis_index,
            coefficient: term.coefficient,
        })
        .ok_or_else(|| {
            Error::InvalidInput("circular continuation names an unknown new class".into())
        })
}

fn validate_new_state(
    continuation: &CircularCoordinateContinuation,
    old_coordinate: &CircularCoordinate,
    target: &[CircularClassTerm],
    space: &crate::CohomologySpace,
) -> Result<()> {
    let unique = continuation.topology.kind == CohomologyContinuationKind::Unique;
    if continuation.coordinate.is_some() != unique {
        return Err(Error::InvalidInput(
            "circular artifact continuation coordinate does not match its status".into(),
        ));
    }
    let Some(coordinate) = &continuation.coordinate else {
        return Ok(());
    };
    if coordinate.modulus != old_coordinate.modulus
        || coordinate.scale.to_bits() != old_coordinate.scale.to_bits()
        || coordinate.tolerance.to_bits() != old_coordinate.tolerance.to_bits()
    {
        return Err(Error::InvalidInput(
            "continued circular coordinate uses different parameters".into(),
        ));
    }
    checked_class(space, coordinate)?;
    if target != coordinate.class {
        return Err(Error::InvalidInput(
            "continued coordinate is not the unique target class".into(),
        ));
    }
    Ok(())
}
