use crate::*;

use super::execution::collapse_and_solve;
use super::routing::*;
use super::*;
use crate::collapse::verify::verify_dense;
use crate::distances;

fn grid(side: usize) -> DistanceMatrix {
    let mut points = Vec::new();
    for i in 0..side {
        for j in 0..side {
            points.push(vec![i as f64, j as f64]);
        }
    }
    DistanceMatrix::from_points(&points).unwrap()
}

fn bits(d: &Diagram) -> Vec<(usize, u64, u64)> {
    d.bars
        .iter()
        .map(|b| (b.dim, b.birth.to_bits(), b.death.to_bits()))
        .collect()
}

/// Run `f` and report how many conversions to the full storage form it
/// made. The counter is thread-local and each test owns its thread.
fn counting<T>(f: impl FnOnce() -> T) -> (usize, T) {
    distances::SQUARE_BUILDS.with(|c| c.set(0));
    let value = f();
    (distances::SQUARE_BUILDS.with(|c| c.get()), value)
}

#[cfg(feature = "cli")]
fn clipped(dist: &DistanceMatrix, threshold: f64) -> distances::clipped::Clipped {
    use crate::distances::clipped::Selection;

    let mut selection = Selection::new(threshold);
    for i in 1..dist.len() {
        for j in 0..i {
            selection.push(dist.get(i, j));
        }
    }
    selection.finish().unwrap()
}

#[cfg(feature = "cli")]
fn check_clipped(dist: &DistanceMatrix, params: &RipsParams) {
    let threshold = params.threshold.unwrap();
    for engine in [Engine::Auto, Engine::Sparse] {
        let request = params.clone().with_engine(engine);
        let expected = rips_persistence(dist, &request).unwrap();
        let actual = solve_clipped(clipped(dist, threshold), &request).unwrap();
        assert_eq!(bits(&actual), bits(&expected), "{request:?}");
    }
}

#[cfg(feature = "cli")]
#[test]
fn clipped_grids_preserve_tied_merges_and_essential_loops() {
    let dist = grid(4);
    for max_dim in [0, 1] {
        check_clipped(&dist, &RipsParams::new(max_dim).with_threshold(1.0));
    }
}

#[cfg(feature = "cli")]
#[test]
fn clipped_h1_matches_dense_on_prefix_and_fallback() {
    // Three cliques admit a prefix trial without triggering compact storage.
    for diagonal in [1.0, 2.0] {
        let mut weights = Vec::new();
        for v in 1..102 {
            for u in 0..v {
                weights.push(match (u, v) {
                    (0, 1) | (1, 2) | (2, 3) | (0, 3) => 0.5,
                    (0, 2) => diagonal,
                    _ if u / 34 != v / 34 => 4.0,
                    (0 | 34 | 68, _) => 1.0,
                    _ => 3.0,
                });
            }
        }
        let dist = DistanceMatrix::from_condensed(weights).unwrap();
        let params = RipsParams::new(1).with_threshold(3.0).with_modulus(3);
        let packed = clipped(&dist, 3.0);
        let edges = packed.num_edges();
        assert!(graph_routes(dist.len(), edges));
        assert!(!prefix::prefer_compact(dist.len(), edges, &params));
        let trial = prefix::try_h1_prefix(&packed, &params, 3.0, edges).unwrap();
        assert_eq!(trial.is_some(), diagonal == 1.0);
        check_clipped(&dist, &params);
    }
}

#[test]
fn flat_points_match_dense_diagrams_across_routes() {
    // At threshold 1 the square has an essential H1 class and the fifth point is isolated.
    let points = [0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0, 4.0, 1.0];
    let dense = DistanceMatrix::from_flat_points(&points, 2).unwrap();
    for max_dim in [0, 1] {
        for threshold in [None, Some(1.0)] {
            let mut params = RipsParams::new(max_dim);
            params.threshold = threshold;
            let expected = bits(&rips_persistence(&dense, &params).unwrap());
            let square = params.clone().with_dense_storage(DenseStorage::Square);
            for (request, builds) in [
                (params.clone(), 0),
                (params.clone().with_threads(3), 0),
                (params.with_edge_collapse(), 0),
                (square.clone().with_engine(Engine::Sparse), 0),
                (square.with_engine(Engine::Dense), 1),
            ] {
                let (built, diagram) =
                    counting(|| rips_persistence_flat_points(&points, 2, &request).unwrap());
                assert_eq!(built, builds, "{request:?}");
                assert_eq!(bits(&diagram), expected, "{request:?}");
            }
        }
    }
}

#[test]
fn on_demand_h0_matches_dense_at_every_cut() {
    let points: Vec<_> = (0..91).map(|i| (i * 17 % 31) as f64).collect();
    let dense = DistanceMatrix::from_flat_points(&points, 7).unwrap();
    for threshold in [None, Some(0.0), Some(15.0), Some(f64::INFINITY)] {
        let mut params = RipsParams::new(0);
        params.threshold = threshold;
        let expected = rips_persistence(&dense, &params).unwrap();
        let actual = rips_persistence_flat_points(&points, 7, &params).unwrap();
        assert_eq!(bits(&actual), bits(&expected));
    }
}

#[test]
fn h0_clouds_match_square_reduction_across_the_tree_cutoff() {
    use super::points::PointPlan;

    for (n, d) in [(8, 2), (64, 6), (65, 6), (128, 2), (129, 2)] {
        let mut points = vec![0.0; n * d];
        for (i, row) in points.chunks_exact_mut(d).enumerate() {
            row[0] = (i % 2) as f64;
            row[d - 1] = (i / 2 % 2) as f64;
        }
        points[0] = -f64::MAX;
        points[d] = f64::MAX;
        let cloud = distances::FlatPoints::borrow(&points, d).unwrap();
        let dense = DistanceMatrix::from_flat_points(&points, d).unwrap();
        let below_one = f64::from_bits(1.0f64.to_bits() - 1);
        for threshold in [None, Some(below_one), Some(1.0), Some(f64::INFINITY)] {
            let mut params = RipsParams::new(0).with_modulus(3);
            params.threshold = threshold;
            let plan = PointPlan::select(&cloud, &params, None).unwrap();
            assert_eq!(
                matches!(plan, PointPlan::Prim(..)),
                n <= if threshold.is_some() { 64 } else { 128 }
            );
            let actual = rips_persistence_flat_points(&points, d, &params).unwrap();
            let square = params
                .with_engine(Engine::Dense)
                .with_dense_storage(DenseStorage::Square);
            let expected = rips_persistence(&dense, &square).unwrap();
            assert_eq!(bits(&actual), bits(&expected), "{n} points, {threshold:?}");
        }
    }
}

#[test]
fn flat_points_reject_invalid_inputs_and_settings() {
    for max_dim in [0, 1] {
        let params = RipsParams::new(max_dim).with_threshold(1.0);
        let points = [0.0, 1.0];
        assert!(rips_persistence_flat_points(&points, 0, &params).is_err());
        assert!(rips_persistence_flat_points(&points, 3, &params).is_err());
        assert!(rips_persistence_flat_points(&[f64::NAN], 1, &params).is_err());
        for invalid in [
            params.clone().with_threshold(-1.0),
            params.clone().with_threshold(f64::NAN),
            params.with_modulus(4),
        ] {
            assert!(matches!(
                rips_persistence_flat_points(&points, 1, &invalid),
                Err(Error::InvalidInput(_))
            ));
        }
    }
}

// The frozen rule, pinned against its constants. A change to either
// constant fails here first, before it reaches a measurement.
#[test]
fn the_routing_rule_holds_its_constants() {
    assert!(!may_route(N_MIN - 1, 1.0), "under N_MIN nothing routes");
    assert!(may_route(N_MIN, 1.0));
    assert!(
        may_route(N_MIN, f64::INFINITY),
        "an infinite threshold routes"
    );
    for bad in [f64::NAN, -1.0] {
        assert!(!may_route(N_MIN, bad), "threshold {bad} must not route");
    }
    // The last accepted and the first rejected edge count, to the
    // edge. Four fifths of C(n, 2) is not always an integer, so the
    // cutoff can fall between two counts, and each case names the two
    // counts it falls between.
    for (n, last_routed) in [
        (N_MIN, 396usize),
        (33, 422),
        (100, 3960),
        (1001, 400_400),
        (4000, 6_398_400),
    ] {
        let pairs = n * (n - 1) / 2;
        assert_eq!(last_routed, 4 * pairs / 5, "{n}: the cutoff moved");
        assert!(density_routes(n, 0), "{n}: an empty graph routes");
        assert!(density_routes(n, last_routed), "{n}: the cutoff routes");
        assert!(!density_routes(n, last_routed + 1), "{n}: one edge over");
        assert!(!density_routes(n, pairs), "{n}: a complete graph");
    }
}

// The budget, at the byte, in both regimes. Below 2897 points the
// matrix is under 32 MiB and the floor decides; above it the matrix
// does. The last edge that fits is `(budget - 24 n - 8) / 24`.
#[test]
fn the_conversion_budget_gates_at_the_byte() {
    let small = 1000;
    assert!(pair_count(small) * 8 < MIN_CONVERSION_BYTES);
    let last_fit = ((MIN_CONVERSION_BYTES - 24 * small as u128 - 8) / 24) as usize;
    assert_eq!(last_fit, 1_397_101);
    assert!(memory_routes(small, last_fit));
    assert!(!memory_routes(small, last_fit + 1));

    let large = 20_000;
    let budget = pair_count(large) * 8;
    assert!(budget > MIN_CONVERSION_BYTES);
    let last_fit = ((budget - 24 * large as u128 - 8) / 24) as usize;
    assert_eq!(last_fit, 66_643_333);
    assert!(memory_routes(large, last_fit));
    assert!(!memory_routes(large, last_fit + 1));
}

// A near-clique the density cutoff alone would route: 2000 points with
// three quarters of the pairs at or below the threshold. The graph
// keeps over a million edges and about 36 MB against a 32 MiB budget,
// so Auto refuses it. The test counts the edges of a real matrix and
// stops at the decision, because the reduction itself is not cheap.
#[test]
fn a_large_near_clique_stays_dense() {
    let n = 2000;
    let data: Vec<f64> = (0..n * (n - 1) / 2)
        .map(|k| if k % 4 == 0 { 3.0 } else { 1.0 })
        .collect();
    let dist = DistanceMatrix::from_condensed(data).unwrap();
    let threshold = 1.0;
    let edges = dist.count_edges_at(threshold);
    assert!(edges > 1_000_000, "{edges} edges");
    assert!(may_route(n, threshold));
    assert!(density_routes(n, edges), "the density cutoff accepts it");
    assert!(!memory_routes(n, edges), "the budget must refuse it");
    assert!(!graph_routes(n, edges));
}

// The frozen storage rule, pinned against its constants, the same way
// the routing rule is.
#[test]
fn the_storage_rule_holds_its_constants() {
    assert!(!square_size_fits(1024), "1024 points stay compact");
    assert!(
        square_size_fits(1025),
        "1025 points may take both triangles"
    );
    assert!(square_size_fits(8191), "8191 points fit the byte budget");
    assert!(!square_size_fits(8192), "8192 points exceed it");
    assert_eq!(square_extra_bytes(8191), 268_402_688);

    // The work test is `edges * max_dim >= (READS_PER_CELL - 1) * n`:
    // the dim-0 walk over the whole matrix contributes one read per
    // cell on its own, and the rest has to come from the columns above
    // it.
    for n in [1025usize, 2400, 8191] {
        let last_refused = (SQUARE_READS_PER_CELL as usize - 1) * n - 1;
        assert!(!square_work_pays(n, last_refused, 1), "{n}: one edge under");
        assert!(
            square_work_pays(n, last_refused + 1, 1),
            "{n}: at the cutoff"
        );
        // A second dimension doubles the reads, so half the edges do.
        assert!(
            square_work_pays(n, last_refused / 2 + 1, 2),
            "{n}: max_dim 2"
        );
    }
    assert!(!square_work_pays(2400, 863, 1), "a low threshold refuses");
    assert!(
        square_work_pays(2400, 14_273, 1),
        "a sparse block graph pays"
    );
}

// The storage form follows the routing decision. A routed run holds no
// distance matrix at all, so it builds no full form, not even when the
// caller forces one. The fixture asserts that the rule would have
// selected the full form, so it cannot stop testing the interaction
// when a constant moves.
#[test]
fn a_routed_run_never_builds_the_full_form() {
    let n = 1030;
    let dist = band(n, 4);
    let threshold = resolved_threshold(&dist, &RipsParams::new(1));
    let edges = dist.count_edges_at(threshold);
    assert!(
        may_route(n, threshold) && graph_routes(n, edges),
        "the fixture must route: {edges} edges"
    );
    assert!(
        square_size_fits(n) && square_work_pays(n, edges, 1),
        "the storage rule must want the full form here"
    );

    let params = RipsParams::new(1);
    let mut reference = None;
    for storage in [
        DenseStorage::Auto,
        DenseStorage::Compact,
        DenseStorage::Square,
    ] {
        let p = params.clone().with_dense_storage(storage);
        let (built, diagram) = counting(|| rips_persistence(&dist, &p).unwrap());
        assert_eq!(built, 0, "{storage:?}: a routed run stays compact");
        let bits = bits(&diagram);
        assert_eq!(*reference.get_or_insert(bits.clone()), bits, "{storage:?}");
    }

    // The same input on the dense engine, where the rule does decide.
    for (storage, want) in [
        (DenseStorage::Auto, 1),
        (DenseStorage::Compact, 0),
        (DenseStorage::Square, 1),
    ] {
        let p = params
            .clone()
            .with_engine(Engine::Dense)
            .with_dense_storage(storage);
        let (built, diagram) = counting(|| rips_persistence(&dist, &p).unwrap());
        assert_eq!(built, want, "{storage:?}: conversions");
        assert_eq!(bits(&diagram), *reference.as_ref().unwrap(), "{storage:?}");
    }
}

// Below the size bound `Auto` keeps the compact form, `Square` still
// converts, and every form gives one diagram. The matrix is small, so
// this covers the whole engine and storage product cheaply.
#[test]
fn every_storage_form_gives_one_diagram() {
    let dist = grid(6);
    assert!(
        !square_size_fits(dist.len()),
        "the fixture is under the bound"
    );
    let params = RipsParams::new(2);
    let mut reference = None;
    for engine in [Engine::Auto, Engine::Dense, Engine::Sparse] {
        for storage in [
            DenseStorage::Auto,
            DenseStorage::Compact,
            DenseStorage::Square,
        ] {
            let p = params
                .clone()
                .with_engine(engine)
                .with_dense_storage(storage);
            let (built, diagram) = counting(|| rips_persistence(&dist, &p).unwrap());
            let dense_run = engine == Engine::Dense
                || (engine == Engine::Auto
                    && !graph_routes(
                        dist.len(),
                        dist.count_edges_at(resolved_threshold(&dist, &p)),
                    ));
            let want = usize::from(dense_run && storage == DenseStorage::Square);
            assert_eq!(built, want, "{engine:?}, {storage:?}: conversions");
            let bits = bits(&diagram);
            assert_eq!(
                *reference.get_or_insert(bits.clone()),
                bits,
                "{engine:?}, {storage:?}"
            );
        }
    }
}

/// A band matrix: `d(i, j)` is `|i - j|` within `width` and absent
/// outside it. Every row holds an absent pair, so the enclosing radius
/// is infinite and the graph stays sparse at any threshold.
fn band(n: usize, width: usize) -> DistanceMatrix {
    let mut data = Vec::with_capacity(n * (n - 1) / 2);
    for i in 1..n {
        for j in 0..i {
            data.push(if i - j <= width {
                (i - j) as f64
            } else {
                f64::INFINITY
            });
        }
    }
    DistanceMatrix::from_condensed(data).unwrap()
}

// A dense matrix of mostly absent pairs has a sparse graph even with no
// threshold, and its enclosing radius is infinite, so the default and
// the explicit infinite threshold are the same run. A matrix with no
// absent pair keeps every pair and stays dense.
#[test]
fn an_infinite_threshold_routes_on_density() {
    let n = 40;
    let dist = band(n, 3);
    assert_eq!(dist.enclosing_radius(), f64::INFINITY);
    let edges = dist.count_edges_at(f64::INFINITY);
    assert_eq!(edges, 3 * n - 6, "the band holds its own edges");
    assert!(may_route(n, f64::INFINITY) && graph_routes(n, edges));

    let complete = grid(7);
    let n = complete.len();
    let all = complete.count_edges_at(f64::INFINITY);
    assert_eq!(all, n * (n - 1) / 2, "every pair of a grid is finite");
    assert!(!graph_routes(n, all), "a complete matrix stays dense");

    // The routed diagram, against the dense one, on both spellings of
    // the infinite threshold.
    let params = RipsParams::new(2);
    let dense = rips_persistence(&dist, &params.clone().with_engine(Engine::Dense)).unwrap();
    for threshold in [None, Some(f64::INFINITY)] {
        let mut p = params.clone();
        p.threshold = threshold;
        for engine in [Engine::Auto, Engine::Sparse] {
            let got = rips_persistence(&dist, &p.clone().with_engine(engine)).unwrap();
            assert_eq!(bits(&got), bits(&dense), "{threshold:?}, {engine:?}");
        }
    }
}

// The routed path against the dense one on an input the rule accepts.
// The fixture asserts its own routing, so it cannot quietly stop
// testing the conversion when a constant moves.
#[test]
fn a_routed_input_gives_the_dense_diagram() {
    let side = (N_MIN as f64).sqrt().ceil() as usize + 1;
    let dist = grid(side);
    let threshold = 1.5;
    let edges = dist.count_edges_at(threshold);
    assert!(
        may_route(dist.len(), threshold) && graph_routes(dist.len(), edges),
        "the fixture must route: {} points, {edges} edges",
        dist.len()
    );
    let params = RipsParams::new(1).with_threshold(threshold);
    let dense = rips_persistence(&dist, &params.clone().with_engine(Engine::Dense)).unwrap();
    for engine in [Engine::Auto, Engine::Sparse] {
        let got = rips_persistence(&dist, &params.clone().with_engine(engine)).unwrap();
        assert_eq!(bits(&got), bits(&dense), "{engine:?}");
    }
}

// The default threshold of a dense input is its enclosing radius, and
// of a sparse one is no threshold at all. Routing must carry the dense
// default across, or the routed filtration would be larger.
#[test]
fn routing_carries_the_dense_default_threshold() {
    let side = (N_MIN as f64).sqrt().ceil() as usize + 1;
    let dist = grid(side);
    let radius = dist.enclosing_radius();
    let params = RipsParams::new(1);
    let auto = rips_persistence(&dist, &params).unwrap();
    let explicit = rips_persistence(
        &dist,
        &params
            .clone()
            .with_engine(Engine::Sparse)
            .with_threshold(radius),
    )
    .unwrap();
    assert_eq!(bits(&auto), bits(&explicit));
    // Every pair of this grid is finite, so no threshold at all would
    // admit strictly more edges than the enclosing radius does.
    assert!(dist.count_edges_at(radius) < dist.len() * (dist.len() - 1) / 2);
}

#[test]
fn pipeline_runs_serial_collapse() {
    let dist = grid(5);
    let plain = rips_persistence(&dist, &RipsParams::new(2)).unwrap();
    let params = RipsParams::new(2).with_threads(4).with_edge_collapse();
    let mut captured = None;
    let diagram = collapse_and_solve(&dist, &params, |c| {
        captured = Some(c.clone());
        Ok(())
    })
    .unwrap();
    let captured = captured.expect("report must see the collapse");
    verify_dense(&dist, None, &captured).unwrap();
    assert_eq!(captured.certificate.algorithm_version(), 1);
    let mut a = diagram;
    let mut b = plain;
    a.canonicalize();
    b.canonicalize();
    assert_eq!(a.bars, b.bars);
}

fn check_flat_diagrams(points: &[f64], dimensions: usize, threshold: Option<f64>) {
    let dense = DistanceMatrix::from_flat_points(points, dimensions).unwrap();
    let graph = threshold.map(|t| {
        PointCloudGraph::build_flat(points, dimensions, PointCloudParams::new(t)).unwrap()
    });
    for max_dim in (0..dense.len().max(1)).chain([usize::MAX]) {
        let modulus = if max_dim == usize::MAX { 32749 } else { 2 };
        let mut params = RipsParams::new(max_dim).with_modulus(modulus);
        params.threshold = threshold;
        let actual = bits(&rips_persistence_flat_points(points, dimensions, &params).unwrap());
        let square = params
            .clone()
            .with_engine(Engine::Dense)
            .with_dense_storage(DenseStorage::Square);
        let expected = rips_persistence(&dense, &square).unwrap();
        assert_eq!(actual, bits(&expected), "{points:?} {params:?}");
        if let Some(graph) = &graph {
            let expected = rips_persistence_sparse(graph.matrix(), &params).unwrap();
            assert_eq!(actual, bits(&expected), "{points:?} {params:?}");
        }
    }
}

#[test]
fn axis_lines_match_dense_and_threshold_graph_diagrams() {
    let tiny = f64::from_bits(1);
    let below_one = f64::from_bits(1.0f64.to_bits() - 1);
    let rows = [
        [-0.0, 4.0, 2.0],
        [0.0, 4.0, -0.0],
        [0.0, 4.0, tiny],
        [-0.0, 4.0, 0.0],
        [0.0, 4.0, 1.0],
    ];
    for threshold in [None, Some(-0.0), Some(tiny), Some(below_one), Some(1.0)] {
        check_flat_diagrams(&[], 1, threshold);
        check_flat_diagrams(&[2.0], 1, threshold);
        check_flat_diagrams(rows.as_flattened(), 3, threshold);
        check_flat_diagrams(&[2.0; 21], 7, threshold);
        // The final row differs in a second coordinate by one subnormal step.
        check_flat_diagrams(&[0.0, 0.0, 1.0, 0.0, 1.0, tiny], 2, threshold);
    }
    for threshold in [None, Some(f64::MAX), Some(f64::INFINITY)] {
        check_flat_diagrams(&[-f64::MAX, f64::MAX], 1, threshold);
        check_flat_diagrams(&[f64::MAX, 0.0, -f64::MAX, -0.0], 1, threshold);
    }
}

#[test]
#[cfg(target_pointer_width = "64")]
fn direct_point_diagrams_accept_a_worker_budget() {
    for (data, cutoff) in [
        ([0.0, 2.0, 0.0, -1.0, 0.0, 1.0], 1.0),
        ([0.0, 2.0, -0.0, 2.0, 1.0, 1.0], -0.0),
    ] {
        let cloud = distances::FlatPoints::borrow(&data, 2).unwrap();
        let params = RipsParams::new(2).with_threshold(cutoff).with_threads(4);
        let graph = PointCloudGraph::build_flat(&data, 2, PointCloudParams::new(cutoff)).unwrap();
        let expected = rips_persistence_sparse(graph.matrix(), &params).unwrap();
        let plan =
            points::PointPlan::select(&cloud, &params, Some(graph.stats().strategy)).unwrap();
        let mut edges = 0;
        assert_eq!(bits(&plan.solve(cutoff, Some(&mut edges))), bits(&expected));
        assert_eq!(edges, graph.matrix().num_edges());
    }
}

#[test]
fn axis_line_index_limit_depends_on_factorization() {
    // Two triangles and 62 isolates fit separately. C(68, 34) exceeds u64::MAX.
    let points: Vec<_> = (0..64).map(f64::from).chain([0.0, 0.0, 1.0, 1.0]).collect();
    let params = RipsParams::new(usize::MAX).with_threshold(0.0);
    assert!(matches!(
        rips_persistence_flat_points(&points, 1, &params),
        Err(Error::IndexOverflow { n: 68, dim: 67, .. })
    ));
    for mode in [GraphFactorization::Auto, GraphFactorization::Force] {
        let request = params.clone().with_factorization(mode);
        let diagram = rips_persistence_flat_points(&points, 1, &request).unwrap();
        assert_eq!(bits(&diagram), vec![(0, 0, f64::INFINITY.to_bits()); 64]);
    }
}

#[test]
fn point_validation_preserves_the_first_error() {
    for (dim, message) in [(0, "non-finite coordinate"), (1, "modulus must be a prime")] {
        let params = RipsParams::new(dim).with_modulus(4);
        let error = rips_persistence_flat_points(&[f64::NAN], 1, &params).unwrap_err();
        assert!(error.to_string().contains(message), "{error}");
    }
}

#[test]
fn a_point_prefix_preserves_all_ladder_intervals() {
    let points: Vec<_> = (0..1024)
        .flat_map(|i| [f64::from(i / 2), f64::from(i % 2)])
        .collect();
    let cloud = distances::FlatPoints::borrow(&points, 2).unwrap();
    for (modulus, threads) in [(2, 1), (3, 2)] {
        let params = RipsParams::new(1)
            .with_modulus(modulus)
            .with_threads(threads);
        let short = prefix::try_cloud_prefix(&cloud, &params).unwrap().unwrap();
        let public = rips_persistence_flat_points(&points, 2, &params).unwrap();
        assert_eq!(bits(&public), bits(&short));
        assert_eq!(short.in_dim(0).filter(|b| b.death == 1.0).count(), 1023);
        assert_eq!(short.in_dim(0).filter(|b| b.is_essential()).count(), 1);
        let bars = short.in_dim(1).map(|b| (b.birth, b.death));
        assert!(bars.eq(std::iter::repeat_n((1.0, 2.0_f64.sqrt()), 511)));
    }
}

#[test]
fn short_edge_orders_match_independent_boundary_reduction() {
    use crate::reduce::EdgeKey;

    let mut seed = 42_u64;
    for n in 2..=10 {
        for _ in 0..64 {
            let weights = (0..n * (n - 1) / 2)
                .map(|_| {
                    seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                    (seed >> 61) as f64
                })
                .collect();
            let dist = DistanceMatrix::from_condensed(weights).unwrap();
            let (edges, _) = EdgeKey::through(&dist, 5.0);
            let expected = oracle::rips_persistence_oracle(&dist, 1, Some(5.0));
            let result = small_h1::solve(n, &edges, false).unwrap();
            assert_eq!(bits(&result), bits(&expected));
        }
    }
}

#[test]
fn eliminating_a_younger_loop_preserves_the_older_one() {
    // Adding 34 forces the older cocycle to change by the younger one.
    // Only their sum extends until 01 enters.
    let inf = f64::INFINITY;
    let dist =
        DistanceMatrix::from_condensed(vec![5.0, 1.0, 1.0, 1.0, 2.0, inf, 1.0, 3.0, inf, 4.0])
            .unwrap();
    let params = RipsParams::new(1).with_threshold(5.0);
    let diagram = rips_persistence(&dist, &params).unwrap();
    let loops: Vec<_> = diagram.in_dim(1).map(|b| (b.birth, b.death)).collect();
    assert_eq!(loops, [(2.0, 5.0), (3.0, 4.0)]);
}

#[test]
fn high_rank_bipartite_graph_falls_back_without_partial_bars() {
    let input = (0..32).flat_map(|u| (32..64).map(move |v| (u, v, 1.0)));
    let graph = SparseDistanceMatrix::from_triplet_iter(64, input).unwrap();
    let (edges, _) = crate::reduce::EdgeKey::through(&graph, 1.0);
    assert!(small_h1::solve(64, &edges, false).is_none());
    let params = RipsParams::new(1);
    let diagram = rips_persistence_sparse(&graph, &params).unwrap();
    assert_eq!(diagram.in_dim(0).count(), 64);
    assert_eq!(diagram.in_dim(1).count(), 961);
    assert!(diagram.in_dim(1).all(|bar| bar.is_essential()));
}

#[test]
fn direct_h1_handles_wide_points_and_overflowing_pairs() {
    let mut points = [[0.0; 33]; 6];
    points[1][0] = 1.0;
    points[2][0] = 1.0;
    points[2][32] = 1.0;
    points[3][32] = 1.0;
    points[4][10] = -f64::MAX;
    points[5][10] = f64::MAX;
    for cut in [None, Some(1.0), Some(2.0_f64.sqrt()), Some(f64::INFINITY)] {
        check_flat_diagrams(points.as_flattened(), 33, cut);
    }
}

#[test]
fn late_joins_and_tied_births_preserve_canonical_order() {
    use crate::reduce::EdgeKey;

    // Two squares are born at zero. A younger square dies before one of them.
    // Two bridges join the squares after the first two deaths. Vertex 12 stays isolated.
    let mut weights = vec![f64::INFINITY; 13 * 12 / 2];
    for (base, birth, death) in [(0usize, 0.0, 6.0), (4, 0.0, 2.0), (8, 1.0, 3.0)] {
        for (u, v) in [(0, 1), (1, 2), (2, 3), (0, 3)] {
            weights[(base + v) * (base + v - 1) / 2 + base + u] = birth;
        }
        weights[(base + 2) * (base + 1) / 2 + base] = death;
    }
    weights[4 * 3 / 2 + 3] = 4.0;
    weights[8 * 7 / 2 + 7] = 5.0;
    let dist = DistanceMatrix::from_condensed(weights).unwrap();
    for cutoff in [0.0, 3.0, 5.0, 6.0] {
        let (edges, _) = EdgeKey::through(&dist, cutoff);
        let expected = oracle::rips_persistence_oracle(&dist, 1, Some(cutoff));
        let actual = small_h1::solve(13, &edges, false).unwrap();
        assert_eq!(bits(&actual), bits(&expected));
    }
}
