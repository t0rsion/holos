//! Worker budget for the parallel regions of one solve.
//!
//! [`RipsParams::threads`](crate::RipsParams::threads) is the most workers a
//! run may use, not the number every region must use. A region with little
//! work runs faster on one thread: the split, the joins, and the cold
//! per-worker scratch cost more than the work itself. Each region therefore
//! turns its own work estimate into a worker count, and one worker means the
//! serial path.
//!
//! A decision table in the tests pins the worker counts at each crossover.

/// Build a private worker pool for one stage of a solve.
pub(crate) fn thread_pool(threads: usize) -> crate::Result<rayon::ThreadPool> {
    debug_assert!(threads > 1);
    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .map_err(|error| crate::Error::Io(format!("thread pool: {error}")))
}

/// A parallel region of a solve. Each region has its own work unit.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) enum Region {
    /// Filling the lower triangle of a point cloud. Work counts point pairs.
    Distances,
    /// Sorting a simplex slice: the edge list before the dim-0 walk, and
    /// the assembled columns of one dimension. Work is the element count.
    Sort,
    /// Testing dim-0 cycle edges for a zero-apparent cofacet. Work is the
    /// cycle edge count, or the bound the dim-0 walk has before it counts
    /// them. With activation rows, each tied diameter is one batch.
    Prefilter,
    /// Cofacet assembly of one dimension. Work is the source simplex count.
    Assemble,
    /// Column reduction of one dimension. Work is the column count.
    Reduce,
}

impl Region {
    /// Work per worker before the region splits.
    const fn work_per_worker(self) -> usize {
        match self {
            Region::Distances => 65_536,
            Region::Sort => 10_000,
            Region::Prefilter => 64,
            Region::Assemble => 128,
            Region::Reduce => 16,
        }
    }
}

/// Workers to put on `work` units of `region` under a budget of `threads`.
/// The result is 1 (the serial path) up to `threads`.
pub(crate) fn workers(region: Region, work: usize, threads: usize) -> usize {
    if threads <= 1 {
        return 1;
    }
    (work / region.work_per_worker()).clamp(1, threads)
}

/// Each row gives the region, work, requested threads, and expected workers.
#[cfg(test)]
const DECISIONS: &[(Region, usize, usize, usize)] = &[
    (Region::Distances, 131_071, 8, 1),
    (Region::Distances, 131_072, 8, 2),
    (Region::Distances, 262_144, 4, 4),
    (Region::Sort, 0, 8, 1),
    (Region::Sort, 19_999, 8, 1),
    (Region::Sort, 20_000, 8, 2),
    (Region::Sort, 20_000, 2, 2),
    (Region::Sort, 100_000, 2, 2),
    (Region::Sort, 100_000, 4, 4),
    (Region::Sort, 100_000, 8, 8),
    (Region::Sort, 235_503, 8, 8),
    (Region::Prefilter, 98, 8, 1),
    (Region::Prefilter, 127, 8, 1),
    (Region::Prefilter, 128, 8, 2),
    (Region::Prefilter, 256, 8, 4),
    (Region::Prefilter, 512, 8, 8),
    (Region::Prefilter, 1_024, 2, 2),
    (Region::Prefilter, 1_793, 8, 8),
    (Region::Prefilter, 146_240, 8, 8),
    (Region::Assemble, 255, 8, 1),
    (Region::Assemble, 256, 8, 2),
    (Region::Assemble, 1_942, 8, 8),
    (Region::Assemble, 1_942, 4, 4),
    (Region::Reduce, 4, 8, 1),
    (Region::Reduce, 31, 8, 1),
    (Region::Reduce, 32, 8, 2),
    (Region::Reduce, 48, 2, 2),
    (Region::Reduce, 48, 8, 3),
    (Region::Reduce, 110, 8, 6),
    (Region::Reduce, 614, 8, 8),
    // A budget of one keeps every region serial, whatever the work.
    (Region::Sort, 1_000_000, 1, 1),
    (Region::Reduce, 1_000_000, 1, 1),
];

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn decision_table_is_pinned() {
        for &(region, work, threads, want) in DECISIONS {
            let got = workers(region, work, threads);
            assert_eq!(
                got, want,
                "{region:?}: work={work} threads={threads} gives {got} workers, pinned at {want}"
            );
        }
    }

    #[test]
    fn workers_never_exceed_the_budget() {
        for region in [
            Region::Distances,
            Region::Sort,
            Region::Prefilter,
            Region::Assemble,
            Region::Reduce,
        ] {
            for threads in 1..=16 {
                for work in [0, 1, 63, 1_000, 1_000_000, usize::MAX] {
                    let got = workers(region, work, threads);
                    assert!(got >= 1 && got <= threads, "{region:?} {work} {threads}");
                }
            }
        }
    }
}
