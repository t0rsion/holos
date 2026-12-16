# holos

[![CI](https://github.com/t0rsion/holos/actions/workflows/ci.yml/badge.svg)](https://github.com/t0rsion/holos/actions/workflows/ci.yml)
[![crates.io](https://img.shields.io/crates/v/holos-tda)](https://crates.io/crates/holos-tda)
[![docs.rs](https://img.shields.io/docsrs/holos-tda)](https://docs.rs/holos-tda)
![MSRV](https://img.shields.io/crates/msrv/holos-tda)

holos computes exact Vietoris-Rips persistent homology over a prime field
Z/p. Selected H1 classes, circular coordinates, and finite degree-Rips
modules come with artifacts that a separate program, `holos-check`,
verifies.

![Persistence diagram and the cycle of the longest H1 bar][figure]

[figure]: https://raw.githubusercontent.com/t0rsion/holos/main/docs/figure.png

The figure shows a persistence diagram and the cycle of its longest H1 bar.
`docs/figure.py` draws it with `holos_tda.rips_cycles`.

The crates.io package is `holos-tda`, the Rust library is `holos_tda`, and
the binary is `holos`. The checker package is `holos-tda-check` and its
binary is `holos-check`. The Python package is `holos-tda`, its import is
`holos_tda`, and its command is `holos-tda`.

## Quick start

### Python

```sh
python -m pip install holos-tda
```

```python
import holos_tda

points = [(0, 0), (1, 0), (1, 1), (0, 1)]
bars = holos_tda.rips_points(points)
print([bar for bar in bars if bar[0] == 1])
```

The four sides close a loop at distance 1. The diagonals fill it at
distance `sqrt(2)`, so the list contains one H1 bar.
With `threshold=1`, that bar has `death == math.inf` because the
filtration stops before the diagonals enter.

`points` is a sequence of points or an `(n, d)` array. `bars` is a list of
`(dim, birth, death)` tuples, sorted by dimension, then birth, then death.
An essential class has `death == math.inf`. The call computes H0 and H1
over Z/2 up to the enclosing radius. Set `max_dim`, `threshold`,
`modulus`, and `n_jobs` to change that. The diagram is identical at any
`n_jobs`. The default is one worker. Use `n_jobs=-1` for all CPUs
available to the process.

To use the ripser.py interface, install NumPy with
`python -m pip install numpy`. The function accepts the ripser.py
arguments and returns the same result keys by default. It also accepts
`n_jobs` and `do_cycles`. With `do_cycles=True`, the result includes
`cycles`. The prime `coeff` must be below 32768. With `do_cocycles=True`,
`maxdim` must be at most 1. At `maxdim=0`, `cocycles` is `[[]]`.
Sparse matrices and metrics other than Euclidean require SciPy.

```python
from holos_tda import ripser

result = ripser(points, maxdim=1, coeff=2)
diagrams = result["dgms"]
```

Holos computes in float64 and ripser.py in float32, so diagram values
can differ in the last float32 bits. A short bar can disappear when
both endpoints round to the same value.

For multiple clouds or a differentiable loss, see
[Batch features and PyTorch](#batch-features-and-pytorch). The solver
runs on the CPU. To check a selected H1 class later, pass
`keep_source=True` to `rips_points_batch`.

### Command line

```sh
cargo install holos-tda
printf '0,0\n1,0\n1,1\n0,1\n' > points.csv
holos points.csv
```

The diagram goes to stdout in Ripser format. H0 tracks connected
components and H1 tracks loops. Each interval includes its birth and
excludes its death. A blank death means the class survives through the
last scale computed. To try the command without installing the Rust
package, use `uvx holos-tda points.csv`.

To save a table with columns `dim,birth,death`, run

```sh
holos points.csv --threshold 1 --output csv > bars.csv
```

The row `1,1,inf` records the loop that survives at the cutoff.

Use one row per point with the same number of finite coordinates in
each row. Omit the header or start it with `#`. Keep sample IDs in a
separate file in the same order. The first point has label 0. Blank
lines and comments consume no label. A row can end in a comma.

To verify the loop and compute a phase for each point, select the first
class over Z/47. Automatic lifting needs an odd prime. The checker
verifies the class, birth cycle, death witness, and coordinate together.

```sh
cargo install holos-tda-check
holos points.csv --modulus 47 --representatives classes.json
holos list-classes classes.json
holos persistent-circular points.csv loop.hsph --class-spaces classes.json \
    --space 0 --basis 0
holos-check loop.hsph --emit class-json
holos-check loop.hsph --emit cycle
holos-check loop.hsph --emit phases
```

The listing gives one row per class. Copy the `--space` and `--basis`
arguments from the same row. Equal intervals can have several basis
vectors. An empty listing means no H1 interval of positive length
survived. If the original run used `--threshold`, repeat that option
when building the proof. The listing reads the JSON without checking
the source graph. `--emit class-json` replays the proof
and prints the checked class ID, interval, and basis selection.

`--emit cycle` prints one `u v coefficient` row per
edge of the checked birth cycle. Match `u` and `v` to the point labels.
The rows need not form an ordered walk. Each phase row gives the point
label and its phase in turns. For a class proof alone, use
`persistent-class` with the same selection.

### Rust

```rust
use holos_tda::{DistanceMatrix, RipsParams, rips_persistence};

fn main() -> holos_tda::Result<()> {
    let points = vec![
        vec![0.0, 0.0],
        vec![1.0, 0.0],
        vec![1.0, 1.0],
        vec![0.0, 1.0],
    ];
    let distances = DistanceMatrix::from_points(&points)?;
    let diagram = rips_persistence(&distances, &RipsParams::new(1))?;
    for bar in diagram.bars {
        println!("H{}: [{}, {})", bar.dim, bar.birth, bar.death);
    }
    Ok(())
}
```

`rips_persistence_flat_points` takes a row-major `&[f64]`, the number of
coordinates per point, and a `&RipsParams`. For H0 alone, the default
settings use linear scratch space. To keep the matrix for other runs,
use `DistanceMatrix::from_flat_points`. For distances from one point, use
`DistanceMatrix::euclidean_row`. For a sparse weighted graph, use
`SparseDistanceMatrix` and `rips_persistence_sparse`.

## Install

```sh
python -m pip install holos-tda
cargo install holos-tda
cargo install holos-tda-check
cargo add holos-tda
```

The Python wheels cover Linux (x86_64 and aarch64), macOS (x86_64 and
aarch64), and Windows (x86_64), for Python 3.9 and later. The extension
uses the stable ABI. NumPy is optional. The Python functions `ripser`,
`rips_lifetimes`, `rips_points_batch`, `rips_cycles`, and
`rips_cycles_sparse` require it.

From a checkout:

```sh
cargo install --path crates/holos-tda
cargo install --path crates/holos-tda-check
```

The `holos-tda` crate has a default `cli` feature. It builds the `holos`
binary and the `holos_tda::cli` module, and it pulls in clap, serde, and
serde_json. A library user can drop them:

```sh
cargo add holos-tda --no-default-features
```

## Compute a diagram

Choose the format by the contents of the file. Use `--format` to
override the default.

| Data | CLI format | Default for | Python function |
|---|---|---|---|
| One point per row | `point-cloud` | `.csv`, `.pts`, `.xyz` | `rips_points` |
| Distances below the diagonal, in row order | `lower-distance` | Other files | `rips_condensed` takes the **upper** triangle in SciPy order |
| Zero-based `u v distance` rows | `sparse` | Always specify the format | `rips_sparse` |

A missing sparse edge stays absent at every scale. By default, the CLI
infers the number of vertices from the largest index plus one. To include
isolated vertices beyond that index, use `--format sparse --vertex-count N`.
Set `N` to the total vertex count. For commands that read two graphs, the
count applies to both. Repeat these options whenever a command reads
the edge list, including `verify-collapse`.

For a symmetric square distance matrix `D` with a zero diagonal, use
`holos_tda.ripser(D, distance_matrix=True)`. In dense and sparse
matrices, positive infinity off the diagonal marks an absent edge.
In a SciPy sparse matrix, a missing entry also marks an absent edge.
An explicit zero off the diagonal gives an edge of weight zero.
SciPy sums duplicate entries first. The diagonal must be zero, and
a pair stored in both triangles must have the same weight in each.

The CLI reads a `.csv` file as points by default. To supply distances,
save the entries below the diagonal in row order and use
`--format lower-distance`.

```sh
holos points.csv --threads 4
printf '1\n2 1\n1 2 1\n' > data.lower
holos data.lower --format lower-distance --dim 2 --modulus 3
printf '0 1 1\n1 2 1\n2 3 1\n0 3 1\n' > graph.spr
holos graph.spr --format sparse --threshold 1
```

To add two isolated vertices to this square, pass `--vertex-count 6`
or call `rips_sparse(6, edges)` in Python. Three H0 bars then survive.

For a large lower triangle, put each row on a separate line. The CLI
buffers whole lines. With the default options, `holos data.lower --dim 0`
updates a forest as it reads each row and discards the processed rows.
For higher dimensions, an explicit `--threshold` can reduce memory use
when few distances pass the cutoff. The reader still checks every entry.
Persistent class and coordinate proofs store every finite edge, even
above the cutoff.

The modulus must be a prime below 32768. With an explicit point-cloud
threshold, stderr reports the number of finite edges and the strategy
the graph builder would use. Holos can compute the diagram directly
when only one coordinate varies or the threshold is zero.

For the complete list of commands, run `holos --help`. For the
options of one command, run `holos help persistent-class`, for example.

| Task | Command | Result |
|---|---|---|
| [Inspect H1 cycles](#h1-cycles) | `holos INPUT --cycles FILE` | One cycle per H1 bar |
| [Select a stable class](#cocycles-and-stable-classes) | `holos INPUT --representatives FILE` | Canonical bases grouped by interval |
| [Check a persistent class](#persistent-class-and-coordinate-artifacts) | `holos persistent-class` | Source graph and persistence witnesses |
| [Export a cocycle at one scale](#circular-coordinates) | `holos cohomology` | One H1 basis cocycle in Ripser orientation |
| [Compute phases at one scale](#circular-coordinates) | `holos circular` | Fixed-scale coordinate and optional continuation |
| [Check phases and persistence](#persistent-class-and-coordinate-artifacts) | `holos persistent-circular` | Coordinate with the selected class proof |
| [Query a finite grid](#degree-rips-bipersistence) | `holos bipersistence` | H1 module and requested claims |
| [Certify an explicit complex](#explicit-filtered-complexes) | `holos explicit INPUT ARTIFACT` | Diagram and a reduction certificate |

Use a separate path for each input, artifact, and sidecar. `holos` writes
all named outputs to temporary files before replacing any destination.
It then renames them one at a time. If a rename fails, earlier replacements
remain in place. Shell redirection bypasses staging. The
[format table](#formats-and-the-checker) lists the checks for each file.

## Batch features and PyTorch

With NumPy, pass an array of shape `(samples, points, coordinates)` or
an iterable of clouds. The clouds can differ in size. The worker budget
`n_jobs` covers the whole batch.

```python
import holos_tda as h

square = [(0, 0), (1, 0), (1, 1), (0, 1)]
batch = h.rips_points_batch([square, square[:3]], keep_source=True)
print(batch.lifetimes(2))
print(batch.betti([0.5, 1, 1.5]))

row = batch.lifetime_rows(1)[0, 0]
if row >= 0:
    interval = batch.h1_interval(0, row)
    print(interval.space_index, interval.multiplicity)
    witness = batch.h1_witness(0, row)
    print(batch[0][row], witness.cycle)
    checked = h.verify_persistent_class(witness.artifact, points=square)
```

Each feature matrix has one row per cloud. By default, `lifetimes(k)`
returns the longest finite H1 lifetimes in descending order. Missing
values are zero. `lifetime_rows(k)` gives their indices in each cloud's
full diagram, with `-1` for padding. Ties follow diagram order.
`betti(scales)` counts bars with `birth <= scale < death`, including
bars that survive the cutoff. Set `dim` to select another dimension.
For example, at `threshold=1` the square has one surviving loop.
Its Betti number at 1 is one, but its finite lifetime features are zero.

Use `rips_points_batch` to keep the diagrams for several summaries or to
inspect a feature. For lifetimes alone, `h.rips_lifetimes(clouds, k, dim=1)`
discards each diagram after selecting the longest lifetimes. The feature
matrix must fit in memory.

Both functions read clouds in blocks. Pass a finite iterator for clouds
of different sizes or open an array with `np.load(path, mmap_mode="r")`.
Leave the array unchanged until the call returns.

Use `batch.h1_interval(sample, row)` to inspect an H1 row in a NumPy
or PyTorch batch. For one PyTorch diagram, use `diagram.h1_interval(row)`.
These calls need only the diagram. They return the endpoints, the
zero-based index of the distinct interval, and its multiplicity.

`keep_source=True` saves float64 inputs for later checks. On request,
`h1_witness` builds a proof and checks it with the independent Rust
checker linked into the wheel. When several classes have the same
interval, `h1_witness` and `h1_coordinate` raise `ValueError` unless
you pass a `basis_index` from `interval.basis_indices`.
Neither the diagram row nor its gradient selects a basis class.
The critical pair in the proof can differ from
the edges used for the gradient.

The witness inherits the diagram cutoff. By default, a point cloud
uses its enclosing radius and a sparse graph uses all listed edges.
A zero cutoff is stored as positive zero.

The source check compares all labeled pairwise distances. Different
point clouds can have the same distances.
Each point-cloud proof stores all finite distances, even above the
cutoff. A cloud can fit the diagram solver and exceed the proof limits.

### Differentiate a lifetime

Install the optional dependencies with
`python -m pip install 'holos-tda[torch]'`. Use `holos_tda.torch` for
tensors. The asymmetric quadrilateral below has distinct edge lengths.

```python
import torch
import holos_tda.torch as ht

x = torch.tensor([[[0., 0.], [4., 0.], [4., 3.], [0., 3.5]]], requires_grad=True)
batch = ht.rips_points_batch(x, modulus=47, keep_source=True)
loss = -batch.lifetimes(1).mean()
loss.backward()
print(x.grad)

row = batch.lifetime_rows(1)[0, 0]
if row >= 0:
    print(batch[0].edges[row])
    coordinate = batch.h1_coordinate(0, row)
    print(coordinate.phase)
```

The CPU solver chooses edges in float64. In eager mode, bars and
lifetimes are float64 tensors on the input device, which must support
float64. Treat the returned tensors as read-only. Rankings and proofs use
the original diagram. Gradients use the input dtype, float32 or float64.
Keep subnormal numbers enabled. Flushing them to zero can erase short
bars or produce NaNs during backpropagation. Higher derivatives can lose
precision when coordinates differ by many orders of magnitude.
`lifetime_rows` returns NumPy indices on the CPU.
Scaling all points stretches lifetimes by the same factor when there
is no fixed cutoff. Constrain the scale when maximizing a lifetime.

For one cloud, use `diagram = ht.rips_points(x[0])`. By default,
`diagram.finite()` returns the finite H1 intervals and
`diagram.surviving_births()` returns the births of surviving H1 bars.
For graph weights, `ht.rips_sparse(n, edge_index, weights)` takes one
unordered pair per column of a two-row integer tensor.
Both functions return a diagram with `lifetimes(k)` and
`lifetime_rows(k)` vectors of length `k`. Use a nonnegative index from
`lifetime_rows` for `h1_witness` or `h1_coordinate`. Filtering with
`finite` changes row numbers.

Each diagram's `edges` gives the vertex pairs used to differentiate
birth and death. For sparse graphs, `edge_rows` gives their positions
in `weights`. A missing edge has index `-1`. With the graph and cutoff
fixed, changes smaller than `edge_radius` in every edge weight preserve
these assignments. The ranking of lifetimes can still change.
For example, the intervals `[5, 7)` and `[6, 8)` have distinct endpoints
but equal length. Even with `ties="error"`, `lifetimes(1)` takes the
gradient of the first tied row in the diagram.

A zero radius raises an error by default. With `ties="ordered"`,
autograd holds the selected edges fixed. Relabeling the points can
change the gradient. On the unit square, moving along the ordered
gradient of the H1 lifetime shortens the interval. The longest side
sets the birth and the shorter diagonal sets the death.

The ordered gradient can also miss a bar that opens from zero lifetime.
For right derivatives along a specified motion, use
`holos_tda.rips_directional_points` for points or
`holos_tda.rips_directional_sparse` for graph weights.

`h1_coordinate` returns phases in turns with a separate origin for each
connected component. Use an odd prime for automatic lifting. If that
fails, or with modulus 2, supply an integer cocycle with `integral_lift`.
The proof checks the class and coordinate on the saved graph. It
does not check the gradient. The phases lie outside autograd.

### Follow a loop through a tie

For a small cloud moving along `x + t * v`, use
`rips_directional_points` outside autograd. Here two coincident pairs
separate to form a rectangle of width 1 and height `t`.

```python
import holos_tda as h

x = [(0, 0), (1, 0), (1, 0), (0, 0)]
v = [(0, 0), (0, 0), (0, 1), (0, 1)]
rows = h.rips_directional_points(x, v, check_through=0.5)
loop, = (row for row in rows if row.dim == 1)
print(loop.birth_velocity, loop.death_velocity, loop.opening_order)
```

Both velocities are zero. The lifetime `sqrt(1 + t*t) - 1` opens
quadratically, so `opening_order` is 2. A linear opening has order 1.
Order 0 means the bar already exists at time zero.

With no `threshold`, the motion calculation includes every pair.
If an edge at the threshold leaves the graph immediately for positive
time, the function raises `ValueError`.
Holos orders squared distances exactly for the supplied float64
coordinates and velocities. Rounding distances first can change the
diagram. The optional `check_through` step checks that distinct distance
levels through the cutoff stay apart for all positive times up to the
step. It also checks that excluded edges stay above the cutoff.

### Run the examples

The checkout build requires Rust and Cargo. To inspect the proofs,
[install `holos-check`](#install). Run the scripts in a new directory
because they replace files of the same name.

```sh
python -m pip install scikit-learn './crates/holos-tda-py[torch]'
mkdir runs && cd runs
python ../examples/trace_loss.py
holos-check loss.hspc --emit class-json
python ../examples/digit_loops.py
python ../examples/learn_phase.py
```

- [trace_loss.py](examples/trace_loss.py) differentiates a loss on two
  squares with equal lifetimes. It shows which edges receive the gradient
  and saves a separate choice of basis class in `loss.hspc`.
- [digit_loops.py](examples/digit_loops.py) uses the images bundled with
  scikit-learn. It compares pixel and H1 features for two digit pairs.
  It saves the selected loop in `digit.hspc` and draws it in `digit.svg`.
- [learn_phase.py](examples/learn_phase.py) trains channel weights with a
  topological loss on simulated recordings. It compares the result with
  time-based methods and saves `drift.hsph` and `shuffled.hsph`.
  The matching `.npz` files contain the weighted points and the
  simulator's reference angles in radians.

The phase example averages the angular error of a nearest neighbor
over the test set, excluding nearby times. The excess is the error
above the best available neighbor in clean phase.

Each phase proof covers the first test recording. The reference angles come
from the simulator and are outside the proof. The alignment score allows
a common phase offset and reversal. Winding counts whole turns of the
reference angle around the checked cycle, modulo the prime. The class
factor compares the reference and checked cocycles on the active graph
at birth. A nonzero factor means the two classes span the same line.
Doubling the reference frequency can preserve that line and destroy
phase alignment. `None` means no factor works.

Run `holos-check digit.hspc --emit cycle` to inspect the checked edges,
or `holos-check drift.hsph --emit phases` to read the phases.
Run `cd ..` to return to the checkout.

## H1 cycles

Each H1 bar gets one representative cycle over Z/p. The cycle has boundary
zero. Its latest edge in filtration order is the bar's birth edge, with
coefficient one. For a finite bar, the cycle is a boundary at the death
scale.

```sh
holos points.csv --cycles cycles.json
```

The file `cycles.json` holds a `holos-h1-cycles-v1` document. Each record
has the bar's `birth` and `death`, the `birth_edge`, and `terms` as
`[u, v, coefficient]` rows with `u < v`. An essential bar has `death` null.

```python
diagram, cycles = holos_tda.rips_cycles(points)
h1 = [bar for bar in diagram if bar[0] == 1]
```

`cycles[k]` is an `(m, 3)` int64 array of `[u, v, c]` rows for `h1[k]`.
For sparse input, pass the vertex count and edge rows directly.

```python
edges = [(0, 1, 1.0), (1, 2, 1.0), (2, 3, 1.0), (0, 3, 1.0)]
bars, cycles = holos_tda.rips_cycles_sparse(4, edges)
```

The sparse cycle is essential because neither diagonal is present.
With `holos_tda.ripser(points, do_cycles=True)`, use `maxdim >= 1`.
In the result, `result["cycles"][k]` corresponds to `result["dgms"][1][k]`.

In Rust, `rips_cycles` and `rips_cycles_sparse` return a
`CycleDiagram` that holds the diagram and one `HomologyCycle` per H1 bar.
A `HomologyCycle` holds `CycleTerm` values.

To share the cohomology reduction between cycles and cocycles, use
`holos points.csv --cycles cycles.json --representatives classes.json` or
`holos_tda.ripser(points, do_cycles=True, do_cocycles=True)`. Rust exposes
`rips_cycles_with_classes` and `rips_cycles_with_classes_sparse`.
For repeated intervals, the two bases have independent orders. A cycle
can pair to zero with the cocycle at the same position. Use a
[persistent class artifact](#persistent-class-and-coordinate-artifacts)
for a cycle that pairs to one with a selected class.

A finite bar's cycle comes from a homology reduction restricted to the
death triangles. The code checks each reduced column against the pairing
of the cohomology engine and returns an error if they disagree. An
essential bar's cycle is its birth edge plus the path between its endpoints
in the spanning forest of the H0 deaths.

Cycle representatives depend on the basis. Cycle runs do not support
edge collapse. The H1 reduction is serial. It stores some zero-length
pairs by triangle index and expands their boundaries on demand. Other
reduced columns stay in memory. There is no fixed memory limit.

## Cocycles and stable classes

A stable class record is one canonical H1 cocycle for one H1 bar. Equal
intervals share a group, and a finite class is represented at the largest
scale below its death.

```sh
holos graph.spr --format sparse --dim 1 --modulus 47 \
    --representatives classes.json
```

```python
bars, classes = holos_tda.rips_points_classes(points, modulus=47)
result = holos_tda.ripser(points, coeff=47, do_cocycles=True)
cocycle = result["cocycles"][1][0]
```

Each Python class record has `group_id`, `id`, `basis_index`, `birth`,
`death`, `essential`, `modulus`, `scale`, `terms`, and source
`provenance`. `rips_condensed_classes` and `rips_sparse_classes` take the
other inputs. With `do_cocycles=True`, `ripser` returns an `(m, 3)` int64
array of `[i, j, value]` rows per H1 bar, in the ripser.py orientation.
Class records and `holos-check --emit cocycle` use `(u, v, k)` with
`u < v`. In the ripser.py orientation the same term is
`(v, u, (-k) mod p)` for the prime `p`. Even with the same edge
orientation, two tools can choose different multiples of a class.

In Rust, `rips_persistence_with_classes` returns an `ExplainedDiagram`.
`rips_persistence_with_classes_sparse` takes a sparse graph. Class runs
reduce H1 serially without splitting the graph into blocks. With edge
collapse enabled, they reduce the collapsed graph and lift H1 classes
back to the original graph. The lift restores removed edges in reverse
order. For each restored edge active at the representative scale, the
lift chooses the coefficient that makes the cocycle sum to zero around
the witness triangle. Holos checks the lifted cocycles and recomputes
the canonical basis on the original graph. Essential H1 classes use
the same representative scale as a run without collapse on that input.

`HOLOSCOL` certifies the collapse only. To check a class independently,
build a persistent class proof on the original input with collapse
disabled. The record must match a canonical class on that input.

Requests that include cycles keep every edge-triangle pair, even at
equal birth and death.

`cohomology_space` and `cohomology_relation` compute canonical fixed-scale
cohomology bases in any bounded dimension, and the exact relations between
the bases of two graphs. For H1 of the square at distance 1, run

```sh
holos cohomology points.csv --at 1 --homology-dim 1
```

Pass a second graph after `points.csv` to compute the relation on their
common active subcomplex.

## Circular coordinates

To compute phases at one scale, export a basis cocycle with
`holos cohomology`. Pass the same graph, scale, and modulus to
`holos circular`. The cocycle file carries no scale or field.

```sh
printf '0 1 1\n1 2 1\n2 3 1\n0 3 1\n' > graph.spr
holos cohomology graph.spr --format sparse --at 1 --modulus 47 \
    --homology-dim 1 --cocycle class.cocycle --basis 0
holos circular graph.spr class.cocycle coordinate.hcc \
    --format sparse --at 1 --modulus 47 --phases phase.txt
holos-check coordinate.hcc --emit component-phases
```

`phase.txt` has one whitespace-separated `vertex phase` pair per row
and no header. Phases are in turns in `[0, 1)`. To recover these rows
from a verified fixed-scale or persistent coordinate, use `--emit phases`.
With `--emit component-phases`, each row has the form `vertex root phase`.
The root is the smallest vertex label in the active component. Each root
has phase zero. Compare phases only within the same component.

`--cocycle FILE --basis INDEX` exports one cocycle from the first graph's
H1 basis. Indices start at zero. The file uses ripser.py's
`u v coefficient` rows. Reversing an edge negates its coefficient.
Over Z/47, `3 2 46` and `2 3 1` represent the same term. `holos circular`
accepts signed coefficients and drops inactive edges. It puts the smaller
endpoint first and adds repeated terms modulo the prime. It rescales the
cocycle so its first nonzero coefficient in endpoint order is one.

`holos cohomology` defaults to Z/2 and `holos circular` to Z/47 for raw
rows. For an odd prime, automatic lifting tests centered representatives
of nonzero multiples of the cocycle. If none is closed over the
integers, another lift may still exist. With modulus two, supply a lift
and omit `--continue-to`.

For `--integral-lift FILE`, list active edges as `u v coefficient` rows
with `u < v` in strictly increasing order of `(u, v)`. Omit zero terms.
The signed coefficients must have absolute value at most `2^31`.
For every active triangle with `u < v < w`, the lift satisfies
`c(u,v) + c(v,w) - c(u,w) = 0` over the integers. Omitted terms are zero.
Modulo the prime, the lift must equal the same nonzero multiple of the
input cocycle on every edge.

To select a persistent class, pass the JSON from `--representatives`.

```sh
holos graph.spr --format sparse --dim 1 --modulus 47 \
    --representatives classes.json
holos circular graph.spr classes.json coordinate.hcc --format sparse \
    --class 0 0 --phases phase.txt
holos-check coordinate.hcc
```

`--class SPACE BASIS` selects zero-based positions in the JSON. The record
supplies the field and the representative scale. The command checks the
active-graph binding and the consistency of the field, interval, and class
identity.

In Python, the cocycle from `ripser` feeds `circular_coordinates`:

```python
import numpy as np
import holos_tda

square = np.array([[0, 0], [1, 0], [1, 1], [0, 1]], dtype=float)
distances = np.linalg.norm(square[:, None] - square[None, :], axis=-1)
result = holos_tda.ripser(distances, distance_matrix=True, coeff=47,
                          do_cocycles=True)
birth, death = result["dgms"][1][0]
coordinate = holos_tda.circular_coordinates(
    distances,
    result["cocycles"][1][0].tolist(),
    float(np.nextafter(death, 0.0)),
    modulus=47,
)
phase = coordinate["coordinate"]["phase"]
artifact = coordinate["artifact"]
```

The square has one finite H1 bar. `circular_points`,
`circular_condensed`, and `circular_sparse` take the other inputs. Their
`_class` variants take records from the matching `rips_*_classes`
function. Pass `other` or `other_triplets` to compare a changed graph on
the same labeled vertices. The continuation result is `unique`,
`ambiguous`, `no_extension`, or `no_nonzero_continuation`. Holos computes
a new phase only for a unique nonzero target. In that case,
`holos-check` accepts `--emit continued-phases` and
`--emit continued-component-phases` for the second graph.

The Rust path returns the class, integral cocycle, field multiplier,
divisibility, gauge-fixed potential, phase, energy, and relative residual.
`CircularCoordinateArtifact::build_continuation` returns the artifact and
the continuation together. To bind an existing continuation,
`from_continuation` recomputes the relation and checks the selected class
and all possible targets. Both `from_coordinate` and `from_continuation`
check each supplied coordinate's class, integer lift, field multiplier,
divisibility, and harmonic potential.

`HOLOSCC` stores the active edge endpoints at one fixed scale. It omits
edge weights, phases, and solver diagnostics. The checker rebuilds the
active flag complexes and verifies the class, lift, potential, and any
continuation. It derives phases from the potential. The check does not
cover persistence endpoints or the original weighted graph.
Harmonic smoothing gives each active edge equal weight.

Fixed-scale H1 construction enumerates the active triangles. For a
continuation, the two graphs share the checker's edge and triangle limits.
The checker applies the same limits separately to their intersection.

## Index capacity

The engine numbers each simplex with a 64-bit combinadic index. Over Z/p
with p odd, the engine stores the coefficient next to the index, which
leaves fewer index bits than Z/2 has. The index must fit at every
dimension through `max_dim + 1`.

Run `holos max-vertices --dim 2 --modulus 47` to print the limit for H2
over Z/47. The bound does not estimate memory or running time.

`holos_tda.max_vertices(max_dim, modulus)` in Python and
`holos_tda::max_vertices` in Rust return the most points that fit. The
engine checks this bound before allocating each binomial table. With
graph factorization, it checks higher dimensions separately for each
block that needs reduction. An `Error::IndexOverflow` reports `n`, `dim`,
`modulus`, and `max_vertices`.

| Homology dimension | Modulus | Most points |
|---|---|---|
| 2 | 2 | 145,056 |
| 2 | 3 | 102,570 |
| 2 | 32749 | 10,782 |

The bound covers index capacity only. It does not estimate memory or
running time, and an input below the bound can still be too large to run.

## Performance

The scalar engine uses implicit cohomology with clearing, emergent pairs,
apparent pairs, and sparse cofacet enumeration. Its tie-breaking and output
conventions match Ripser. `Engine::Auto` can convert a dense input to a
sparse graph. For diagrams through H1, it can also skip later edges
when each forms a triangle with two shorter edges and no loop remains
at the earlier cutoff. With `threads` above one, the engine can reduce
columns of the same dimension in parallel. The determinism tests compare
diagrams bit for bit across thread counts.

`benchmarks/compare.py` compares holos with ripser, giotto-ph, and
ripser.py on a pinned corpus. Install NumPy, SciPy, `holos-tda`,
`giotto-ph`, and `ripser` in the interpreter named by `--python`.

```sh
cargo build --release
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
NUMEXPR_NUM_THREADS=1 RIPSER_BIN=/path/to/ripser \
RIPSER_COEFF_BIN=/path/to/ripser-coeff \
taskset -c 0-3,12-15 benchmarks/compare.py --threads 4
```

The CPU list above selects four physical cores and their siblings on
the benchmark host. Adjust it to the local topology. The caller pins the
processes and limits numerical libraries to one thread. `--dry-run`
prints the plan.
`--only` selects corpus entries, `--tools` selects tools, and `--reps`
sets the number of timed runs. The record is `benchmarks/results_compare.md`.

The corpus has eight seeded point clouds. The generator is
`benchmarks/gen_cloud.py`. The threshold is the stated factor times the
enclosing radius.

| Entry | Family | Points | Ambient dimension | Seed | Max dim | Modulus | Threshold factor | Input |
|---|---|---|---|---|---|---|---|---|
| `cube-n1500` | cube | 1500 | 3 | 11 | 1 | 2 | 1.0 | lower distance |
| `sphere-n1500` | sphere | 1500 | 3 | 12 | 1 | 2 | 1.0 | lower distance |
| `torus-n1200` | torus | 1200 | 3 | 13 | 1 | 2 | 1.0 | lower distance |
| `clusters-n2000` | clusters | 2000 | 3 | 14 | 1 | 2 | 1.0 | lower distance |
| `cube-d5-n1000` | cube | 1000 | 5 | 15 | 1 | 2 | 1.0 | lower distance |
| `sphere-h2-n700` | sphere | 700 | 3 | 16 | 2 | 2 | 0.6 | lower distance |
| `torus-z3-n1000` | torus | 1000 | 3 | 17 | 1 | 3 | 1.0 | lower distance |
| `cube-sparse-n2000` | cube | 2000 | 3 | 18 | 1 | 2 | 0.25 | sparse triplets |

The holos CLI at one thread is the reference. Every other run must produce
the same diagram, or its row is marked INVALID. Two endpoints match when
`|x - y| <= 1e-5 * max(1, |x|, |y|)`, and infinite endpoints must both be
infinite.

For dense inputs, the holos CLI and ripser read the same lower-distance
file. The Python tools compute distances from the cloud inside each call.
Holos uses float64 for reduction. Giotto-ph and ripser.py use float32.
For the sparse input, both CLIs, `holos_tda.ripser`, and giotto-ph read
the same triplets. The script skips ripser.py for that entry.

Each tool runs once to warm up, then `--reps` times for measurement.

<!-- compare table begin -->
The table gives median wall time in seconds for 5 runs on 2026-12-16.
Each run timed the full process on a 13th Gen Intel(R) Core(TM) i9-13900KS.
Wall time includes input parsing and package imports. The generated
record also gives the Python call time separately.

Other workloads shared the host, so these measurements cannot isolate
the effect of adding threads. Every timed diagram matched the reference
under the rule above.

| Entry | holos, 1 thread | holos, 4 threads | ripser | holos_tda.ripser | giotto-ph, 1 thread | giotto-ph, 4 threads | ripser.py |
|---|---:|---:|---:|---:|---:|---:|---:|
| `cube-n1500` | 0.108 | 0.112 | 1.585 | 0.308 | 3.228 | 3.301 | 3.330 |
| `sphere-n1500` | 0.111 | 0.126 | 1.831 | 0.310 | 3.815 | 3.966 | 4.048 |
| `torus-n1200` | 0.195 | 0.134 | 3.308 | 0.353 | 4.955 | 4.044 | 6.470 |
| `clusters-n2000` | 0.192 | 0.237 | 2.678 | 0.352 | 3.893 | 3.722 | 3.862 |
| `cube-d5-n1000` | 0.063 | 0.065 | 0.645 | 0.210 | 2.186 | 2.045 | 2.179 |
| `sphere-h2-n700` | 0.042 | 0.047 | 4.343 | 0.181 | 5.908 | 4.128 | 10.942 |
| `torus-z3-n1000` | 0.099 | 0.091 | 2.437 | 0.258 | 3.296 | 2.800 | 4.350 |
| `cube-sparse-n2000` | 0.021 | 0.015 | 0.076 | 0.344 | 1.039 | 1.016 | skipped |

<details>
<summary>Peak resident memory in MiB</summary>

Each cell gives the largest peak across the 5 timed runs. Memory
inherited from the parent process before `exec` can set that peak.
Equal values can hide differences between tools.

| Entry | holos, 1 thread | holos, 4 threads | ripser | holos_tda.ripser | giotto-ph, 1 thread | giotto-ph, 4 threads | ripser.py |
|---|---:|---:|---:|---:|---:|---:|---:|
| `cube-n1500` | 22.4 | 22.5 | 102.0 | 63.8 | 280.3 | 323.1 | 331.3 |
| `sphere-n1500` | 23.1 | 23.1 | 163.3 | 64.0 | 342.2 | 410.5 | 396.3 |
| `torus-n1200` | 23.6 | 23.6 | 291.1 | 54.4 | 471.1 | 618.7 | 498.9 |
| `clusters-n2000` | 35.4 | 37.2 | 104.1 | 85.4 | 319.3 | 342.9 | 398.5 |
| `cube-d5-n1000` | 24.6 | 24.6 | 52.6 | 49.6 | 194.0 | 202.5 | 210.0 |
| `sphere-h2-n700` | 24.6 | 24.6 | 44.3 | 43.7 | 165.9 | 170.1 | 493.5 |
| `torus-z3-n1000` | 24.6 | 24.6 | 187.4 | 50.1 | 313.3 | 387.6 | 343.3 |
| `cube-sparse-n2000` | 24.6 | 24.6 | 24.6 | 62.5 | 137.3 | 138.1 | skipped |

</details>
<!-- compare table end -->

## Checked artifacts

Each artifact starts with a format identifier and version. The five
formats that `holos-check` reads include a SHA-256 content digest.
A collapse certificate carries digests of the input and reduced graphs.
Compare the digest with a trusted value to detect changes. The digest
does not authenticate the producer.

### Persistent class and coordinate artifacts

The source-bound workflow starts with a labeled weighted graph, which
can be sparse. It runs the canonical H1 persistence profile at the declared
threshold and prime field. `space_index` selects an interval-ordered class
space. `basis_index` selects its canonical basis vector.

The `HOLOSPC` artifact records the complete source graph, threshold, field,
selected interval and representative scale, canonical cocycle, class
identity, critical pair, and birth cycle. The birth cycle is closed in the
birth complex and pairs to the selected class with value one in the field.
A finite death also records a bounding 2-chain. An essential class has no
death chain. Essentiality is relative to the declared threshold.

An interval group can contain several critical pairs. The artifact uses
one pair to justify the endpoints. Two classes can share both the pair
and the birth cycle. To distinguish them, compare their class IDs or
their `basis_index` values within the group.

The source binding includes vertex labels, every listed source edge weight,
the threshold, the field, and the witness data. The checker rebuilds the
bounded H1 profile, then checks the class identity, critical pair, cycle
closure and pairing, and finite death chain. It certifies the embedded
graph. To associate an artifact with an external dataset, compare the graph
with an expected source graph, or compare the payload digest. That
association does not authenticate the producer.

For either a persistent class or a persistent coordinate, run
`holos-check ARTIFACT --emit source` to inspect the verified graph.
The first line is `# vertex-count N`. The remaining rows give
`u v weight` in increasing endpoint order, including edges above the
threshold. Compare the vertex count and all rows with the expected graph.
The sparse reader skips comments. To reuse this output, pass
`--format sparse --vertex-count N` with the count from the first line.

`HOLOSPH` nests the class artifact. Its coordinate stores an integer lift,
a nonzero `field_multiplier`, `divisibility`, a gauge-fixed potential, and a
residual tolerance. The multiplier relates the integer lift modulo the
field to the selected cocycle. `divisibility` is the positive gcd of the
integer periods and can exceed one. To require a primitive integer class,
check `divisibility == 1`. The [same lifting rules](#circular-coordinates)
apply to fixed-scale and persistent coordinates.

Let `L` be the graph Laplacian, `x` the potential, and `b` the signed
sum of lift coefficients at each vertex. A coefficient `c` on the edge
from `u` to `v` contributes `c` at `u` and `-c` at `v`.
Each component root has potential zero. On the other vertices the
harmonic equations are `Lx = b` and the relative harmonic residual is
`max(abs(Lx - b)) / max(1, max(abs(b)))`.

The smoothed increment from `u` to `v` is `c(u,v) + x[v] - x[u]`.
The phase at vertex `v` is `x[v] mod 1` in turns. Holos uses the full
potential even when `divisibility` exceeds one. Each cycle's winding
number is a multiple of `divisibility` and can be zero.

Both `holos circular` and `holos persistent-circular` default to
`--tolerance 1e-10` and `--max-iterations 10000`. The checker recomputes
the residual and compares it with the declared tolerance. It caps that
tolerance at `1e-8` by default for `HOLOSCC`, `HOLOSPH`, and circular
families in `HOLOSBP`. To set a different cap, run
`holos-check ARTIFACT --max-tolerance R`. The tolerance gives no error
bound on the phase angles.

#### Compare a Ripser cocycle with a checked class

Two cocycles can agree on one loop and differ on another. For an
`H1Witness` or `H1Coordinate`, call
`checked.restricted_cochain_factor(rows, scale=t, modulus=p)` with
integer rows `(u, v, coefficient)`. Either edge orientation works.
Reversing an edge negates its coefficient. Repeated rows add modulo the
prime. Use the same vertex labels and prime as the proof. Choose `t`
from birth through `checked.scale`, inclusive.
Only source edges of weight at most `t` contribute. Check that both tools
include the same edges at this scale after rounding distances.
The comparison cannot establish the origin of the supplied rows.

The method returns `a` in `0 <= a < p` if the input minus `a` times the
checked cocycle is a coboundary at scale `t`. A factor of one means the
classes agree at that scale. They can differ on a loop born later. To
compare on the full active graph, use `t = checked.scale`.

Zero means the input is a coboundary at `t`. `None` means the input fails
a triangle equation or represents a class outside this span. The witness
keeps the decoded graph so each comparison can reuse the checked proof.

With the Python `ripser` package installed, run
[`python examples/compare_cocycles.py`](examples/compare_cocycles.py).
The example tests two changes separately. One alters an edge away
from the selected loop. The other adds a second cocycle. Both
preserve the value on the first cycle.

#### Select a class by index on the command line

```sh
printf '0 1 1\n1 2 1\n2 3 1\n0 3 1\n' > graph.spr
holos persistent-class graph.spr class.hspc --format sparse \
    --space 0 --basis 0 --modulus 47
holos-check class.hspc
holos-check class.hspc --emit class-json > checked.json

holos persistent-circular graph.spr coordinate.hsph --format sparse \
    --space 0 --basis 0 --modulus 47 --record loop.json
holos-check coordinate.hsph
holos-check coordinate.hsph --emit phases > phase.txt
```

Both commands accept `--class-spaces FILE` to check a selection from
`--representatives`. Use the same input and threshold. The command reads
the field from the selected class and compares that class with the one
it computes. An explicit `--modulus` must agree with the file. Without
a file, both CLI commands default to Z/47. Python's indexed class
proofs default to Z/2. Set the modulus explicitly when matching indices
across tools.

With `--class-spaces`, point clouds and lower-distance matrices default
to the enclosing radius. Sparse input and selection by index alone use
all finite edges by default. The checker reports the stored threshold,
the interval, and the class ID. For an essential class, the stored
threshold can be lower than the requested cutoff if both give the same
active edges.

`loop.json` includes the selected cycle and phase values. The checker
reads the binary artifact. It does not check separate JSON or text
files. With `--emit`, it verifies the entire artifact before writing to
stdout. Phase rows use the same `vertex phase` format as `--phases`.

For either proof, `--emit class-json` writes one `holos-checked-h1-v1`
object. It reports the source vertex and edge counts, modulus, threshold,
interval, representative scale, multiplicity, space and basis indices,
and group and class IDs. The edge count includes edges above the cutoff.
An omitted threshold is `null`. An infinite threshold or death is the
string `"inf"`. This summary omits cocycle terms and phases.
For `--class-spaces`, use the file from `--representatives`.

`--emit cocycle` prints the selected cocycle at the
representative scale. The rows give `u v coefficient` with `u < v`.
To reuse the rows with `holos circular`, copy the scale and modulus
from the checker summary. The rows contain field coefficients. An
integral lift must also satisfy the triangle equations over the integers.

`persistent-circular` also accepts `--integral-lift FILE`. Both persistent
commands apply `--max-artifact-bytes` to each artifact, class JSON input,
lift file, and output sidecar separately. The default is 1 GiB.
Increasing this limit does not change the checker's 1 GiB limit or the
limits on vertices, edges, triangles, and terms. A lower threshold can
reduce the triangle count, but the proof still stores every finite edge.

#### Use a class record in Rust

`PersistentClassArtifact::build_for_class` recomputes the H1 basis from
the graph and `RipsParams`. The supplied class record must match the
canonical record exactly, including its provenance. The artifact binds
every supplied edge, even above the threshold.

Before building the graph, use `PersistentClassArtifact::check_parameters`
to check `RipsParams` against `CertificateLimits`. Set `max_dim` to at
least one, disable edge collapse, and use a prime below 32768.
An explicit threshold must be nonnegative and may be infinite.
The Rust proof builder rejects negative zero.

`PersistentClassArtifact::check_source_size` checks vertex and edge
counts and returns a lower bound on the artifact size in bytes. Count
isolated vertices and distinct finite edges. Set `has_threshold` for any
stored threshold, including infinity. The witnesses can still exceed
the term or byte limits.

```rust
use holos_tda::{
    CertificateLimits, CircularCoordinateParams, PersistentClassArtifact,
    PersistentCoordinateArtifact, RipsParams, SparseDistanceMatrix,
    rips_persistence_with_classes_sparse,
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let edges = [(0, 1, 1.0), (1, 2, 1.0), (2, 3, 1.0), (0, 3, 1.0)];
    let graph = SparseDistanceMatrix::from_triplets(4, &edges)?;
    let params = RipsParams::new(1).with_modulus(47);
    let diagram = rips_persistence_with_classes_sparse(&graph, &params)?;
    let record = &diagram.spaces[0].basis[0];
    let limits = CertificateLimits::default();
    let proof =
        PersistentClassArtifact::build_for_class(&graph, &params, record, limits)?;
    let options = CircularCoordinateParams::default();
    let coordinate = PersistentCoordinateArtifact::build(&proof, options, None)?;
    std::fs::write("loop.hsph", coordinate.encode(limits)?)?;
    Ok(())
}
```

Run `holos-check loop.hsph` to check the coordinate and its class proof.

#### Use a class record in Python

Python exposes `persistent_class_sparse`, `persistent_class_condensed`,
`persistent_class_points`, and `persistent_class_square`, with matching
`persistent_circular_*` functions. Pass a record from `rips_*_classes`
with the same input and threshold. For a symmetric square distance
matrix, use `rips_condensed_classes` on its upper triangle in SciPy order,
excluding the diagonal.

```python
from pathlib import Path

import holos_tda

points = [(0, 0), (1, 0), (1, 1), (0, 1)]
sample_ids = ["A", "B", "C", "D"]
bars, classes = holos_tda.rips_points_classes(points, modulus=47)
finite = [c for c in classes if c["death"] is not None]
selected = max(finite, key=lambda c: c["death"] - c["birth"])
proof = holos_tda.persistent_class_points(points, persistent_class=selected)
for edge in proof["cycle"]:
    print(sample_ids[edge["u"]], sample_ids[edge["v"]], edge["coefficient"])
Path("loop.hspc").write_bytes(proof["artifact"])
```

This example selects the longest finite interval and takes the first
class in a tie. Check that `finite` is nonempty on other inputs.
In a class record, `None` marks an essential interval.
Run `holos-check loop.hspc` to check the proof.

Both proof functions return the stored `threshold` and a reusable class
record. To compute phases for the same class, call
`persistent_circular_points` with `persistent_class=proof["class"]` and
`threshold=proof["threshold"]`. For dense input, an omitted threshold
includes all finite edges when selecting by index and uses the enclosing
radius when selecting by record. For an essential class selected by record,
the proof can store the last retained weight when it gives the same graph.

With `persistent_class`, leave `space_index` and `basis_index` at zero.
The record supplies the modulus. An explicit `modulus` must match it.
With indices alone, class proofs default to Z/2 and coordinates to Z/47.
Over Z/2, coordinates require `integral_lift`.

`benchmarks/persistent_demo.py` runs a small producer-to-checker workflow.
It writes selected class and coordinate artifacts, runs `holos-check` as a
separate process, and checks that mutated bytes are rejected.

```sh
HOLOS_CHECK_BIN=holos-check python benchmarks/persistent_demo.py
```

### Degree-Rips bipersistence

At scale `r`, holos first computes each vertex degree in the threshold
graph. It keeps vertices whose degree is at least `k`, then takes the
induced flag complex. Increasing `r` and decreasing `k` gives the two
parameter directions. Degrees are computed before the induced restriction.

By default, `holos bipersistence` builds one node for each pair of a
critical scale and a minimum degree. To declare a smaller grid, supply
both axes. List scales in strictly increasing order and minimum degrees
in strictly decreasing order ending at zero. The last scale sets the
threshold. An explicit `--threshold` must match it.

For a sparse graph, the artifact records every listed edge, including
edges above the threshold. For points and lower triangles, the CLI stores
only edges through the threshold. With no threshold or declared grid,
it uses the enclosing radius for these two formats.

Use `--preflight` without an output path to inspect the grid before
building the H1 module. The JSON on stdout lists both axes and the
counts and limits for nodes and cover maps. If either count exceeds its
limit, the command prints the JSON before it fails. `--max-nodes` changes
only the node limit.

Preflight reads the graph and can compute all pairwise distances for a
point cloud. The counts do not predict memory use or runtime.

```sh
printf '0 1 1\n1 2 1\n2 3 1\n0 3 1\n0 2 2\n1 3 2\n' > square.spr
holos bipersistence square.spr --format sparse --preflight --max-nodes 4 \
    --scale 1 --scale 2 --minimum-degree 2 --minimum-degree 0

printf '0 0\n0 1\n' > region.txt
holos bipersistence square.spr module.hbp --format sparse --max-nodes 4 \
    --scale 1 --scale 2 --minimum-degree 2 --minimum-degree 0 \
    --rectangle 0 0 1 1 --region region.txt \
    --class 0 0 0 --circular --report module.json
holos-check module.hbp
```

The CLI defaults to Z/47 for bipersistence. Grid coordinates index
`scales` and `minimum_degrees` from zero.
Here, `--class 0 0 0` selects the first basis class at scale 1 and
minimum degree 2. This grade has the same active graph and field as
the [exported cocycle](#circular-coordinates). To use that cocycle,
replace `--class 0 0 0` with `--class-cocycle 0 0 class.cocycle`.
At the same grade, cohomologous cocycles select one atlas. Distinct
nonzero multiples select separate atlases and can share a circular phase.

To add a rectangle to the saved grid, use `--reopen` with a new output
path. The command verifies the input and uses its graph, axes, and
modulus. The report includes the saved claims. Solver options apply only
to circular families requested in this call. A request with the same
base grade and base class replaces the saved family.

```sh
holos bipersistence --reopen module.hbp extended.hbp \
    --rectangle 0 0 0 1 --report extended.json
holos-check extended.hbp
```

A region file contains one `scale_index density_index` pair per row. The
comparability graph of those grades must be connected. The generalized
rank is the rank of the canonical map from the diagram limit to its
colimit. For a product rectangle, this value equals the map rank between
its unique minimum and maximum. A connected region without those extrema
gives the nontrivial generalized-rank case.

A class atlas starts with a nonzero class in degree-one cohomology
at a base grade. At each grade above or equal to the base, it records
whether the class has one extension, several extensions, or none.
These grades form the upper parameter cone. The atlas partitions this
cone into connected regions with the same classification and ambiguity
dimension. With `--circular`, holos classifies each extension before
it attempts a coordinate. Ambiguous and empty fibers are
`not_attempted`. Unique extensions report `success`, `lift_failed`, or
`solve_failed`. Only a success carries a phase. A failed lift or solve
does not prove a mathematical obstruction. Automatic family construction
requires an odd prime. In the CLI report, match each family
to its atlas by `base` and `class`. Each term of `class` is a
`[basis_index, coefficient]` pair.

In Python, build a grid with one scale and two minimum degrees from
the edges of the square.

```python
from holos_tda.bipersistence import degree_rips_bipersistence, load_bipersistence_artifact

module = degree_rips_bipersistence(
    4,
    [(0, 1, 1.0), (1, 2, 1.0), (2, 3, 1.0), (0, 3, 1.0)],
    scales=[1.0],
    minimum_degrees=[2, 0],
    modulus=47,
)
region = [(0, 0), (0, 1)]
rank = module.region_rank(region)
module.record_region(region)
atlas = module.record_class_atlas((0, 0), [(0, 1)])
module.record_circular_family(atlas["base"], atlas["base_class"])
with open("module.hbp", "wb") as output:
    output.write(module.artifact)

with open("module.hbp", "rb") as source:
    saved = load_bipersistence_artifact(source.read())
i, j = region[0]
print(saved.scales[i], saved.minimum_degrees[j], saved.modulus)
print(saved.node_ranks)
for entry in saved.circular_families[0]["entries"]:
    if entry["status"] == "success":
        print(entry["grade"], entry["coordinate"]["phase"])
```

Run `holos-check module.hbp` to check the module and its witnesses.
To compare the stored graph with a trusted input, run
`holos-check module.hbp --emit source`. The first line gives the vertex
count, including isolates. The remaining rows give the endpoints and
weight of each stored edge. Python exposes the same graph as
`n, edges = saved.source`. In Rust, `BipersistenceArtifact::source`
returns the vertex count and an edge iterator.

To inspect saved claims, use `load_bipersistence_artifact` in Python or
`BipersistenceArtifact::decode_with_families` in Rust. Both keep the
circular families they recompute during verification. Match each family
to its atlas by `base` and `base_class` in Python. An atlas can have no
recorded family.

Reopening a grid keeps the module rebuilt during verification. Queries
leave the stored claims unchanged. Saving verifies the claims again. In Rust,
`BipersistenceArtifact::decode_with_module` returns the artifact and module
together. In Python, record a new claim and save a separate file.

```python
from holos_tda.bipersistence import reopen_bipersistence_artifact

with open("module.hbp", "rb") as source:
    reopened = reopen_bipersistence_artifact(source.read())
print(reopened.map_rank((0, 0), (0, 1)))
reopened.record_rectangle((0, 0), (0, 1))
with open("extended.hbp", "wb") as output:
    output.write(reopened.artifact)
```

Each `(basis_index, coefficient)` term uses the canonical cohomology basis
of degree one at the selected base grade. Reusing that index at another
grade does not identify the same class. The atlas records the extensions
of the base class to later grades.

`BipersistenceArtifact` stores the weighted graph, grid axes, canonical H1
spaces, every cover map, and selected derived claims. The checker rebuilds
the degree-Rips slices and linear maps. It then checks squares,
generalized ranks, class atlases, and the extension type at each grade.
It verifies every successful circular coordinate. For a failed attempt,
it checks that the extension is unique. It does not distinguish a failed
lift from a failed solve. The producer decoders rerun the computation.
The certificate covers only the declared finite grid.

In Rust, `BipersistenceProofLimits::max_linear_terms` bounds the
coefficient count for each generalized rank query. The checker can
build a restriction map before counting its terms. The limit does not
bound peak memory.

During construction, the module reuses equal active graphs, cohomology
spaces, and cover maps across grid nodes. The artifact still stores each
node and map explicitly for checking.

### Explicit filtered complexes

An explicit complex includes only the simplices you supply. The three
edges of a triangle form a loop. Include the triangular face to fill it.

Use one row per simplex. Write its finite, nonnegative grade followed by
its vertex labels in strictly increasing order. Separate fields with
spaces. List every nonempty face exactly once, including each vertex.
A face can have the same grade as its coface or an earlier grade.

```sh
printf '0 2\n0 7\n0 42\n1 2 7\n1 2 42\n1 7 42\n' > boundary.txt
holos explicit boundary.txt boundary.hexp --dim 1 --modulus 3 --output csv
holos-check boundary.hexp --emit diagram
holos-check boundary.hexp --emit simplices > recovered.txt
holos explicit recovered.txt rebuilt.hexp --dim 1 --modulus 3
```

The diagram contains `1,1,inf` because the triangle has no face filling
the loop. To give the loop a finite death, add the row `2 2 7 42`.
The first number is the grade.

The checker verifies the full proof before printing either output.
`--emit simplices` preserves labels and grades through dimension
`D + 1` for a proof built with `--dim D`. The producer checks higher
simplices but omits them from the proof. Repeat the options in the
first line of `recovered.txt` when rebuilding. The reader treats that
line as a comment.

`ExplicitReductionCertificate::from_simplices` accepts pairs of vertex
lists and scalar grades in Rust. For other grades,
`FilteredSimplicialComplex<G>` accepts simplices grouped by dimension.
`ScalarGrade` gives a total filtration order.
`ProductGrade` records a coordinatewise partial order and requires an
explicit scalar projection before scalar persistence.

`ExplicitReductionCertificate` records one filtration-compatible,
unit-triangular basis change per boundary dimension. The checker
reconstructs every face boundary, checks `D V = R`, checks unique pivots,
and derives the diagram.

```python
from pathlib import Path

import holos_tda

cycle = [([v], 0.0) for v in (2, 7, 42)] + [
    ([2, 7], 1.0),
    ([2, 42], 1.0),
    ([7, 42], 1.0),
]
proof = holos_tda.compile_explicit_persistence(cycle, max_dim=1, modulus=3)
Path("cycle.hexp").write_bytes(proof["artifact"])
```

Run `holos-check cycle.hexp` to check the Python result.

### Edge collapse certificates

`--collapse-edges` removes edges that are dominated at every scale from
their birth to the terminal level. The flag filtration of the reduced graph
has the same diagram as the input, in every dimension. The collapse is
serial, and the reduced graph depends on the vertex labeling.

```sh
holos points.csv --collapse-edges --collapse-certificate points.hcol
holos verify-collapse points.csv points.hcol
```

The `HOLOSCOL` artifact holds the reduced graph and a replayable record of
every removal. `holos verify-collapse` uses the verifier in `holos-tda`.
If the collapse used `--threshold`, repeat it with the same value.
Otherwise, omit it. The verifier checks the input at that threshold,
replays each removal, and compares the remaining vertices, edges, and
weights with the stored reduced graph. It rejects the certificate if
any remaining edge is dominated at every scale from its birth through
the terminal level. `holos-check` does not read `HOLOSCOL`.

In Python, pass `collapse_edges=True` to `rips_points`, `rips_condensed`,
`rips_sparse`, or their `_classes` variants.

### Formats and the checker

`holos-check ARTIFACT` identifies the independent formats from their magic
bytes. It applies bounded decoding before it allocates large collections.

| Format | Meaning | Checked by |
|---|---|---|
| `HOLOSBP` | Finite degree-Rips H1 module and selected claims | `holos-check` |
| `HOLOSPC` | Source-bound selected persistent H1 class, cycle, and death witnesses | `holos-check` |
| `HOLOSPH` | Source-bound persistent circular coordinate nested over `HOLOSPC` | `holos-check` |
| `HOLOSCC` | Fixed-scale circular coordinate and continuation | `holos-check` |
| `HOLOSEXP` | Explicit filtered-complex reduction | `holos-check` |
| `HOLOSCOL` | Edge collapse certificate and reduced graph | `holos verify-collapse` |

`HOLOSBP` is version 2. Its circular-family entries preserve the extension
kind and carry `not_attempted`, `lift_failed`, `solve_failed`, or `success`
status. Only a success carries a nested `HOLOSCC` coordinate. The decoder
rejects version 1 bytes. `HOLOSCOL` is wire version 2 with algorithm
version 1. The decoder rejects wire version 1.

The checker is independent in this sense: `holos-tda-check` does not
depend on `holos-tda`. The two crates share the mathematical specification
and the byte formats. The check is not a proof-assistant verification. The
H1 cycle files, class record JSON, and phase sidecars are not artifacts,
and `holos-check` does not read them.

## Correctness

The fast Rips engine is checked against an independent brute-force oracle
and against pinned Ripser builds. Differential tests cover dense and sparse
engines, prime fields, worker counts, and optimization toggles. The
ignored release test exhausts the registered small graph space.

For each supported artifact, `holos-check` rebuilds the mathematical
objects needed to check the witnesses. Tests cover changed claims,
malformed data, and decoder limits. To bind a result to an external
source, compare that source with the stored inputs.

The repository enforces `#![forbid(unsafe_code)]`, warning-free rustdoc,
and a complexity review of Rust and Python functions. The release gates
are:

```sh
tools/check-release-hygiene.sh
tools/check-complexity.sh
cargo fmt --all -- --check
cargo clippy --all-targets --locked -- -D warnings
RIPSER_BIN=/path/to/ripser RIPSER_COEFF_BIN=/path/to/ripser-coeff \
    cargo test --locked
cargo test --release --locked -- --ignored --test-threads=1
RUSTDOCFLAGS="-D warnings" cargo doc -p holos-tda --no-deps --locked
RUSTDOCFLAGS="-D warnings" cargo doc -p holos-tda-check --no-deps --locked
cargo package -p holos-tda --locked
cargo package -p holos-tda-check --locked
```

CI also builds the workspace with the minimum Rust toolchain declared in
the crate manifests. Python checks install the wheel and the source
distribution. Python artifact tests require `HOLOS_CHECK_BIN` and run that
executable for independent verification.

## Scope and limits

- The core engine computes scalar Vietoris-Rips persistence. The finite
  multiparameter path covers H1 degree-Rips modules only.
- holos does not implement Mapper or dedicated Cech, alpha, or cubical
  persistence engines.
- Dimensions 0 and 1 are the main performance target. Higher dimensions
  use the same core but have combinatorial cost.
- The index capacity above bounds the point count. Memory and running time
  can be the limit first.
- A declared degree-Rips grid says nothing about values between its axes.
  Full critical grids and exact H1 triangle enumeration can be expensive.
- Generalized-rank queries accept finite connected regions. holos does not
  decompose the complete module.
- Persistence uses binary64 distances. The field arithmetic is exact.
- Stable class records bind one labeled complex, interval, and canonical
  basis convention. Equal interval summands can mix under another basis
  convention.
- Persistent cycles and cocycles cover H1 only. Cycle files have no
  independent check.
- Edge collapse is serial. Cycle runs and persistent class proofs do not
  accept edge collapse.
- With `n_perm`, `holos_tda.ripser` returns the diagram of a farthest-point
  subsample, not of the full cloud.

## License

Licensed under either Apache License 2.0 or the MIT License, at your option.
