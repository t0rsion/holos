# Benchmarks

Most runners write a Markdown record in `benchmarks/`. Some also write a
text log or JSON data. Git ignores `results*.md`, `results*.txt`, and
`results*.json`. Timings can vary between runs. A diagram mismatch voids
the corresponding timing.

## Runners

| runner | purpose |
|:--|:--|
| `compare.py` | Cross-tool job: holos, ripser, giotto-ph, and ripser.py |
| `run.sh` | holos against ripser on identical lower-distance files |
| `engine_bench.sh` | Engineering benchmark, not a registered study |
| `north_star.sh` | Registered engine study against ripser and giotto-ph |
| `collapse_bench.sh` | Edge-collapse break-even study |
| `giotto_compare.sh` | Equal-core comparison against giotto-ph |
| `parallel_scaling.sh` | One cloud at several thread counts |
| `sparse_bench.sh` | Sparse and dense inputs for the same graph |
| `research_bench.sh` | Certified explicit and bipersistence workflows |
| `v09_bipersistence.sh` | Registered synthetic bipersistence study |
| `v09_bipersistence_neuroscience.sh` | Registered Gardner bipersistence study |
| `external_bipersistence.sh` | Degree-Rips H1 node ranks against multipers and GUDHI |
| `circular_validation.sh` | Circular coordinates on synthetic and Gardner data |
| `persistent_demo.py` | Persistent class and coordinate artifacts, checked |

Shared helpers: `_common.sh` (provenance), `measure.py` (wall time and peak
RSS), `gen_cloud.py`, `gen_graph.py`, and `densify_to_sparse.py` (seeded
inputs). Set `CARGO` to select a toolchain, for example
`CARGO="cargo +1.92"`. For comparisons with ripser, set `RIPSER_BIN`.
For odd moduli, `compare.py` uses `RIPSER_COEFF_BIN`.
Most shell runners refuse a dirty worktree unless `ALLOW_DIRTY=1`.
`research_bench.sh` requires a clean worktree. `compare.py` records a
dirty worktree and continues.

## compare.py

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    NUMEXPR_NUM_THREADS=1 taskset -c 0-3,12-15 benchmarks/compare.py --help
```

The caller pins the CPUs and limits the numerical libraries to one thread.
The script updates `results_compare.md` after each row. It compares diagrams
from warm-up and timed runs with the holos CLI at one thread. A mismatch
marks the row `INVALID`. Without a reference diagram, a successful run is
`UNCHECKED`. Missing dependencies can leave rows `SKIPPED` even when the
script exits successfully.

For dense inputs, the holos CLI and ripser read the same lower-distance
file. The Python tools compute distances from the cloud inside each call.
Holos uses float64 for reduction. Giotto-ph and ripser.py use float32.
For the sparse input, both CLIs, `holos_tda.ripser`, and giotto-ph read
the same triplets. The script skips ripser.py for that entry.

Wall time covers the whole process. Python rows also report the call time
alone. Ratios compare median wall time with ripser at one thread. Peak RSS
is the maximum child `ru_maxrss` from `wait4` across timed runs. It includes
memory inherited from the parent before `exec`.

## Single-thread comparison with ripser

```sh
RIPSER_BIN=/path/to/ripser ./run.sh
```

- Identical inputs. `gen_cloud.py N 3 42` generates each cloud from the
  stdlib Mersenne Twister. The script converts it once to ripser's
  `lower-distance` format, and both tools read that file.
- Threshold pairing. The default run passes no threshold to either tool, so
  both fall back to the enclosing radius. The fixed runs pass the same
  `--threshold` to both. One maxdim-2 case exercises the dimension-generic
  path.
- Wall time and peak RSS come from `measure.py`. The wall clock is
  `time.monotonic` around the process. Peak RSS is `VmHWM` from
  `/proc/PID/status`, sampled only after the child's `/proc/PID/cmdline`
  shows the target binary, because before exec the child still maps the
  parent interpreter. The child's stdout goes to a file, never a pipe, so a
  large diagram cannot fill the pipe buffer. Linux only.
- Agreement. The script compares both outputs as interval multisets per
  dimension, with an absolute tolerance of 1e-5, which matches ripser's f32
  output. Matching is greedy over sorted bars, not positional. Each result
  block carries a `DIAGRAMS_MATCH yes/no` line.
- Build identity. The header records the commit, each binary's name and
  SHA-256 hash, `holos --version`, the Cargo command, the release profile
  flags, and the compiler versions. If a Makefile sits next to the ripser
  binary, the header includes its build command.

## Other comparison runners

`parallel_scaling.sh` reduces one seeded cloud at several thread counts.
It uses the first count in `THREADS` (one by default) as the baseline for
speedup and checks that all diagrams are identical.

`sparse_bench.sh` builds a k-nearest-neighbor graph from a seeded cloud.
It compares sparse triplets with a lower-distance file that sets absent
pairs to infinity. The CLI chooses the engine automatically. The script
reports time and peak RSS for each input and checks that the diagrams match
exactly.

`giotto_compare.sh` compares holos with giotto-ph's `ripser_parallel` on
identical clouds at matched thread counts. The second section times the
whole holos process and the giotto-ph call alone on one thresholded graph.

- Arm a disables collapse in both tools.
- Arm b runs both tools on the graph that GUDHI collapsed, with further
  collapse disabled.
- Arm c lets each tool collapse the graph.

Each arm checks repeated diagrams against the warm-up before comparing
the two tools. The script skips the whole study if
giotto-ph is missing, the collapse section if SciPy is missing, and arm b
if GUDHI cannot produce the collapsed graph.

## Preregistration: edge-collapse break-even study

`collapse_bench.sh` runs `collapse_corpus.toml`. The corpus fixes the families,
the grid, the sampling rule, and the ordered chains. This section fixes what
each outcome may be called, so a result cannot pick its own criterion
afterwards. The question is whether removing dominated edges before the
reduction pays for the time it costs.

Every entry is reduced three ways from one distance computation:

1. the dense path on the condensed lower-distance file, threshold T;
2. the same distances thresholded at T and run through `--format sparse`
   without collapse;
3. the same triplets with `--collapse-edges`.

Mode 3 against mode 1 mixes two effects, the sparse enumerator and the
collapse. Mode 3 against mode 2 isolates the collapse, so a claim about
collapse rests on both. `densify_to_sparse.py` writes the dense and sparse
inputs from one set of distances. The three diagrams must be identical, with
no tolerance, before any timing is recorded. A mismatch voids the entry.

The screen runs first and decides nothing publicly. The confirmation set is
held out, and the runner enforces that. A screen that finishes cleanly writes
`results_collapse_manifest.txt` with the corpus version, the sha256 of the
corpus, and the id of every screen entry that finished with identical
diagrams. `--confirm` refuses to start unless that manifest exists, its hash
matches the corpus on disk, and every `[[screen]]` id appears in it.
`ALLOW_NO_SCREEN=1` overrides this and writes a `SCREEN-PROTOCOL-BYPASSED`
line at the top of both records, which voids them for the decision rule.

One predeclared rule may extend the confirmation set. If the mode-3 over mode-1
speedup changes sign between two adjacent grid points on one ordered axis (tau,
n, or threads), the midpoint configuration joins the set. A midpoint counts
only if it appears in the `midpoints` note of `[meta.amendments]`. At most six
midpoints are added, and none after a confirmation entry has run.

The decision rule reads confirmation entries only. A qualifying region is two
or more entries of one family's chain that are consecutive by `chain_index`.
Every entry in a region must have identical diagrams across the three modes.
Each median below is over the entries of one region.

- Positive: the median mode-3 speedup over mode 1 is at least 1.15 and over
  mode 2 at least 1.05. Collapse is recommended for that named regime.
- Enumerator-positive: at least 1.15 over mode 1 and below 1.05 over mode 2.
  The sparse enumerator gets the credit. Collapse is neutral between 0.95 and
  1.05 over mode 2, and a measured slowdown below 0.95.
- Conditional: at least 0.95 and below 1.15 over mode 1.
- Negative: otherwise.

If no region reaches 1.15 over mode 1, the grade is conditional or negative on
the median over the whole confirmation set. Collapse stays off by default
whatever the outcome.

The registered interpretation assumes mode 1 uses the dense engine.
`collapse_bench.sh` leaves engine selection on `auto`, which can convert
the lower-distance input to a sparse graph. In that case, comparing modes
1 and 3 cannot establish a gain from sparse enumeration.

```sh
CARGO="cargo +1.92" taskset -c 0-3 ./collapse_bench.sh
# only after a complete screen and any midpoints:
CARGO="cargo +1.92" taskset -c 0-3 ./collapse_bench.sh --confirm
```

Records land in `results_collapse.{txt,md}` and
`results_collapse_confirm.{txt,md}`. Each mode gets one warm-up run and at
least five timed runs, and the tables carry the median, the IQR, and the peak
RSS.

## Registered north-star study

`north_star.sh` measures the engine against ripser and giotto-ph on a
held-out corpus. Its corpus carries the decision rule, the noise rule, the
pinning rule, the validity rule, the arms, the competitors, the timing
protocol, and the sampling rule. The corpus is frozen: later changes add a
numbered amendment, and no entry changes in response to a result. The runner
hashes the corpus before it generates the first input and again before it
times the first run, and stops if the two differ.

The corpora are `north_star_corpus.toml` (the revealed run) and
`north_star_confirm_corpus.toml`, which repeats every entry with new seeds. Set
`CORPUS` to choose one. Both corpora set the controller to CPU 8. The
runner changes its own affinity even under `taskset`. Set
`NS_CONTROLLER_CPU` to choose a different CPU outside the timed cores
and their SMT siblings.

```sh
CARGO="cargo +1.92" RIPSER_BIN=/path/to/ripser \
    RIPSER_COEFF_BIN=/path/to/ripser-coeff RIPSER_F64_BIN=/path/to/ripser-f64 \
    taskset -c 0-3,12-15 ./north_star.sh
```

Protocol:

- One frozen pass in three parts: serial (every arm on one physical core),
  multicore (the entries marked `multicore = true`, holos and giotto-ph at
  four physical cores), and CPU scaling (descriptive, no grade).
- Each holos arm is a git commit named in the corpus. `HOLOS_ARMS` overrides
  the list as `label=commit` items, and the record then says the arms are not
  frozen. The runner builds each commit in a detached checkout.
- A second copy of the final arm's binary, checked to hash the same, runs as
  the A/A control. Its ratios against the final arm define the noise band.
- holos and ripser run as fresh processes timed by `measure.py`, which pins the
  child through `MEASURE_AFFINITY`. giotto-ph is timed in process around the
  `ripser_parallel` call alone, which favors giotto-ph, and the record says so.
- Each command gets one warm-up run, which is also its agreement run. Each
  repetition starts the command cycle one place further on, so every command
  takes every position equally often.
- Every arm and competitor is compared against the final arm's diagram as
  interval multisets. A mismatch voids the entry.
- A ratio whose denominator median is under 20 ms is descriptive and enters no
  grade.
- The runner re-execs itself under `taskset` on a controller CPU outside every
  timed core. It refuses to start when the topology is unknown or a listed
  CPU list does not hold the physical cores it claims. `ALLOW_ANY_TOPOLOGY=1`
  overrides that and marks the run void.
- The manifest `results_north_star_manifest.txt` records the corpus hash, the
  arm commits and binary hashes, the competitor versions, the CPU lists, the
  topology check, and the toolchain. It writes `study_valid=yes` only for a
  complete study: a clean worktree, the frozen corpus, the frozen arms, every
  required competitor, a verified placement, no `NS_ONLY` filter, and no void
  entry. Otherwise it writes `study_valid=no` and lists every reason.

`north_star_tables.py` turns the record into tables, the noise band, and the
grades. It measures nothing. The grades print the strata first, and the
overall median is never read alone.

## Engineering benchmark

`engine_bench.sh` measures holos against ripser on identical inputs. It has no
decision rule and no manifest, and no public claim may cite its numbers. The
corpus `engineering_corpus.toml` holds a tuning set, which is disclosed, and a
landing set with disjoint seeds and sizes. The landing set runs once, after
the constants are frozen. The runner refuses to overwrite a landing record
unless `ALLOW_RERUN=1`.

Every entry names a stratum, an input regime the engine has to meet. The
summary reports a median per stratum first, because a median over unlike
regimes hides the regime that lost. The corpus header lists the strata.

Inputs:

- A cloud entry takes one seeded cloud from `gen_cloud.py` and a threshold
  `T = tau * enclosing radius`. `densify_to_sparse.py` writes the
  lower-distance file and the triplet file from the same distances.
- A graph entry takes one seeded graph from `gen_graph.py`, which writes the
  triplet file alone. Its threshold is `T = tau * (the largest weight drawn)`.
- An entry with `collapse = true` has its graph reduced first by the certified
  serial edge collapse, through `engine-bench --emit-collapsed`. The collapse
  is untimed and the barcode does not change.

Timing:

- The primary total is a fresh process per run, timed by `measure.py`. holos
  and ripser get one warm-up run and `REPS` timed repetitions (default 5).
- `HOLOS_ARMS` names the holos builds as `label=commit` items. The default is
  `tree=@`, the working tree. Any other value is checked out under
  `HIST_DIR/<sha>/`, built there, and recorded by binary sha256. Set
  `REBUILD_HIST=1` to rebuild.
- An arm whose `holos` takes `--engine` runs `auto`, `forced-dense`, and
  `forced-sparse` on one input file, and `sparse-file` on the triplet file.
  The CLI applies engine selection only to dense input. For a graph
  supplied as triplets, all four commands use the sparse engine. The
  in-process driver can widen triplets to a dense matrix.
- The in-process driver `crates/engine-bench` times the parse, the distance
  build, the graph build, and the reduction on separate clocks. It also
  computes the reference diagram and checks its own entry points against it.
  The shell runner checks every holos and ripser run against that reference.
- An entry marks `competitor = "none"` where ripser cannot read its input. The
  runner skips ripser there and still checks the entry against the reference.
- The dense storage form is a second axis that the runner does not walk.
  `--dense-storage auto|compact|square` on `holos` or `engine-bench` times it
  by hand.

```sh
CARGO="cargo +1.92" RIPSER_BIN=/path/to/ripser taskset -c 0-3 ./engine_bench.sh
# once, after the tuning is finished:
CARGO="cargo +1.92" RIPSER_BIN=/path/to/ripser taskset -c 0-3 ./engine_bench.sh --landing
```

Records land in `results_engine_tuning.{txt,md}` and
`results_engine_landing.{txt,md}`. `ONLY` takes a comma-separated list of id
globs, and `ONLY_CONFIGS` a list of configuration names. The record names both
filters. `DRIVER_REPS` (default 3) is the driver's minimum repetition count.
`engine_tables.py` turns the record into tables and stratum medians.
`crates/engine-bench --help` documents the fields the runner parses.

## Workflow and validation runners

`research_bench.sh`, the two `v09_bipersistence` scripts, and
`circular_validation.sh` build on `BUILD_CPUS` (default `0-3`) with
`CARGO_BUILD_JOBS` (default `2`). The research benchmark fixes the run to
`0-3,12-15`. Both bipersistence scripts and `external_bipersistence.sh`
use `AFFINITY` (default `0-3,12-15`). The circular studies and persistent
demo inherit the caller's affinity.

- `research_bench.sh` builds `crates/research-bench` and times production
  and independent checking for an explicit complex and a degree-Rips grid.
  Set `REPS` and `OUTPUT` to control the repetitions and the record.
- `v09_bipersistence.sh` and `v09_bipersistence_neuroscience.sh` run the
  registered degree-Rips studies from `v09_bipersistence/`. The first uses
  synthetic cases and `research-bench`. The second prepares the Gardner
  recording from `--archive` and `--source`. Both check the CLI artifacts
  with `holos-check`.
- `external_bipersistence.sh` compares degree-Rips H1 node ranks over Z/2
  from `holos bipersistence` with multipers and GUDHI on two finite grids.
  It does not check rectangle ranks or replay artifacts. Set `HOLOS_BIN`
  to select a prebuilt CLI. Set `MULTIPERS_PYTHON` to a Python 3.12
  interpreter with the packages in `external_bipersistence_requirements.txt`.
- `circular_validation.sh [--synthetic|--neuroscience|--all]` runs
  `circular_validation.py` and `circular_neuroscience.py`. `CIRCULAR_PYTHON`
  must name an environment with the current `holos_tda` wheel and
  `circular_requirements.txt`. The Gardner study needs `GARDNER_ARCHIVE` and
  `GARDNER_SOURCE`. Every artifact in the tables passes `holos-check`.
- `persistent_demo.py` produces, checks, and plots a small persistent H1
  example. Its header gives the build commands.
