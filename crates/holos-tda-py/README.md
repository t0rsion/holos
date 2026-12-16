# holos-tda

Holos computes Vietoris-Rips persistent homology over a prime field.
Install the Python package and its `holos-tda` command with

```sh
python -m pip install holos-tda
```

## Find a loop

```python
import holos_tda as holos

points = [(0, 0), (1, 0), (1, 1), (0, 1)]
bars = holos.rips_points(points)
print([bar for bar in bars if bar[0] == 1])
```

The sides of the square form a loop at distance 1. Its diagonals fill
the loop at distance `sqrt(2)`. Each bar is a `(dimension, birth, death)`
tuple. With `threshold=1`, the loop has infinite death because the
filtration stops before the diagonals enter.

| Input | Function |
|---|---|
| One row per point | `rips_points(points)` |
| Strict upper triangle in SciPy order | `rips_condensed(distances)` |
| Vertex count and `(u, v, distance)` rows | `rips_sparse(n, edges)` |

All three functions accept `max_dim`, `threshold`, `modulus`, and
`n_jobs`. The default is one worker. With `n_jobs=-1`, the worker budget
follows the process affinity mask where available and falls back to the
system CPU count.

In `rips_sparse`, labels run from zero through `n - 1`. Each unused
label counts as an isolated vertex. For a symmetric square distance
matrix `D` with a zero diagonal, use
`holos.ripser(D, distance_matrix=True)` with NumPy.

## Extract features and differentiate a lifetime

With NumPy, `batch = holos.rips_points_batch([points, points[:3]])`
computes one diagram per cloud. Use `batch.lifetimes(1)` for the longest
finite H1 lifetime per cloud, padded with zeros, or `batch.betti(scales)`
for loop counts. Set `dim` to select another dimension. For lifetimes
alone, `holos.rips_lifetimes(clouds, k)` discards each diagram after
selecting the longest `k` finite lifetimes.

For PyTorch, install `python -m pip install 'holos-tda[torch]'`. Use
float32 or float64 tensors on a device that supports float64.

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
    print(batch.h1_coordinate(0, row).phase)
```

The CPU solver returns float64 endpoints on the input device. Treat the
returned tensors as read-only. Rankings use the original diagram. By default,
a zero edge radius raises an error. With equal edge weights, `ties="ordered"`
differentiates one fixed assignment of edges. New bars that open from
zero lifetime do not contribute to this gradient.

`ht.rips_points` and `ht.rips_sparse` also return diagrams with
`lifetimes(k)` and `lifetime_rows(k)`. Each row index refers to the
full diagram. Padding has index `-1`. With `keep_source=True`,
`h1_witness` and `h1_coordinate` check a selected class on the saved
graph. If an interval repeats, both methods require a `basis_index`
from the interval's `basis_indices`. The phases lie outside autograd.
See the [examples](https://github.com/t0rsion/holos/tree/main/examples)
for classification and phase recovery.

## Inspect cycles and cocycles

Install NumPy with `python -m pip install numpy` to use the ripser.py
interface. Install SciPy for sparse matrices or metrics other than
Euclidean distance.

```python
result = holos.ripser(points, coeff=47, do_cycles=True, do_cocycles=True)
print(result["dgms"][1])
print(result["cycles"][0])
```

For sparse triplets, `rips_cycles_sparse(n, edges)` returns the diagram
and one cycle per H1 bar without SciPy. To inspect the canonical basis
of each interval, use `rips_sparse_classes(n, edges)`.

## Check a selected class and its circular coordinate

Select a record from `rips_points_classes` to build a class proof and
a circular coordinate. Use the input and threshold that produced the
record.

```python
from pathlib import Path

import holos_tda as holos

points = [(0, 0), (1, 0), (1, 1), (0, 1)]
bars, classes = holos.rips_points_classes(points, modulus=47)
proof = holos.persistent_class_points(points, persistent_class=classes[0])
coordinate = holos.persistent_circular_points(
    points, threshold=proof["threshold"], persistent_class=proof["class"]
)
Path("loop.hspc").write_bytes(proof["artifact"])
Path("loop.hsph").write_bytes(coordinate["artifact"])
```

With `persistent_class`, leave `space_index` and `basis_index` at zero.
The record supplies the modulus. An explicit `modulus` must match it.
With indices alone, the class proof defaults to modulus 2 and the
coordinate to 47. Modulus 2 requires an `integral_lift` for the coordinate.

Both results include the class record with its provenance and the
threshold stored in the proof. For dense input, indexed selection with
no threshold includes all finite edges. Selection by record with no
threshold uses the enclosing radius. For an essential class, the proof
can store the last retained weight when it gives the same active graph.
To reuse a class proof for phases, pass `persistent_class=proof["class"]`
and `threshold=proof["threshold"]`.

Install the independent checker with Cargo and check both artifacts.

```sh
cargo install holos-tda-check
holos-check loop.hspc
holos-check loop.hsph
```

Keep sample IDs in input order alongside the proof. To recover the
verified birth cycle in a new Python session, read the saved proof.

```python
from pathlib import Path

import holos_tda as holos

points = [(0, 0), (1, 0), (1, 1), (0, 1)]
checked = holos.verify_persistent_class(Path("loop.hspc").read_bytes(), points=points)
print(checked.cycle)
```

Each tuple gives `(u, v, coefficient)`. The source check compares every
labeled distance with the graph in the proof.

To check the class from a CSV file, select its space and basis indices.

```sh
printf '0,0\n1,0\n1,1\n0,1\n' > points.csv
holos-tda persistent-class points.csv square.hspc --space 0 --basis 0 --modulus 47
holos-check square.hspc
```

The [project guide](https://github.com/t0rsion/holos) also covers
circular coordinates, explicit complexes, and finite degree-Rips grids
in `holos_tda.bipersistence`.
