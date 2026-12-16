"""Tests for source-bound persistent class and selected-coordinate records."""

import hashlib
import inspect
import json
import math
import os
from pathlib import Path
import struct
import subprocess

import pytest

import holos_tda


def test_persistent_condensed_requires_complete_triangle():
    with pytest.raises(ValueError, match="condensed length 2"):
        holos_tda.persistent_class_condensed([1.0, 2.0])


def test_persistent_class_record_contains_checked_witnesses():
    result = holos_tda.persistent_class_sparse(4, _cycle(), threshold=1.0)

    assert result["artifact"].startswith(b"HOLOSPC\0")
    assert result["class"]["basis_index"] == 0
    assert result["class"]["birth"] == 1.0
    assert result["class"]["death"] is None
    assert result["class"]["terms"]
    assert result["critical_pair"]["birth"]["vertices"]
    assert result["critical_pair"]["death"] is None
    assert result["cycle"]
    assert result["bounding_chain"] == []


def test_selected_coordinate_record_contains_class_and_harmonic_data():
    result = holos_tda.persistent_circular_sparse(4, _cycle(), threshold=1.0)

    assert result["artifact"].startswith(b"HOLOSPH\0")
    assert result["class"]["modulus"] == 47
    assert result["class"]["id"]
    coordinate = result["coordinate"]
    assert len(coordinate["phase"]) == 4
    assert coordinate["divisibility"] == 1
    assert len(coordinate["potential"]) == 4
    assert coordinate["integral"]


def _check_artifact(path, payload, *args):
    path.write_bytes(payload)
    return _check_file(path, *args)


def _run_checker(path, *args, status=0):
    checker_name = os.environ.get("HOLOS_CHECK_BIN")
    if not checker_name:
        raise RuntimeError("persistent.py requires HOLOS_CHECK_BIN")
    checker = Path(checker_name)
    if not checker.is_file() or not os.access(checker, os.X_OK):
        raise AssertionError(f"HOLOS_CHECK_BIN is not executable: {checker}")

    result = subprocess.run([checker, path, *args], capture_output=True, text=True)
    assert result.returncode == status, result
    return result.stdout


def _check_file(path, *args):
    return _run_checker(path, *args).splitlines()


def _reject_output(path, *modes):
    for mode in modes:
        assert _run_checker(path, "--emit", mode, status=1) == ""


def _produce(*args):
    with pytest.raises(SystemExit) as status:
        holos_tda.main(list(map(str, args)))
    assert status.value.code == 0


@pytest.mark.parametrize("fill", [False, True])
def test_explicit_proof_replays_the_checked_rows(tmp_path, capfd, fill):
    rows = [
        ([7, 42], 1.0), ([2], -0.0), ([7], 0.0), ([2, 42], 1.0),
        ([42], 0.0), ([2, 7], 1.0), ([900], 0.5),
    ]
    if fill:
        rows.append(([2, 7, 42], 1.25))
    proof = tmp_path / "original.hexp"
    source = tmp_path / "recovered.txt"
    rebuilt = tmp_path / "rebuilt.hexp"
    result = holos_tda.compile_explicit_persistence(rows, max_dim=1, modulus=3)
    proof.write_bytes(result["artifact"])
    diagram = _run_checker(proof, "--emit", "diagram")
    assert diagram.endswith("1,1,1.25\n" if fill else "1,1,inf\n")
    text = _run_checker(proof, "--emit", "simplices")
    assert text.startswith("# --dim 1 --modulus 3\n")
    assert "0.5 900\n" in text
    source.write_text(text)
    _produce("explicit", source, rebuilt, "--dim=1", "--modulus=3", "--output=csv")
    assert capfd.readouterr().out.splitlines() == diagram.splitlines()
    assert proof.read_bytes() == rebuilt.read_bytes()
    _reject_output(proof, "source", "cycle", "phases")
    proof.write_bytes(result["artifact"][:-1])
    _reject_output(proof, "simplices", "diagram")


def test_persistent_bytes_are_accepted_by_holos_check(tmp_path):
    artifacts = {
        "class.hpc": holos_tda.persistent_class_sparse(
            4, _cycle(), threshold=1.0
        )["artifact"],
        "class-above-threshold.hpc": holos_tda.persistent_class_sparse(
            4, _cycle(extra_edge=2.5), threshold=1.0
        )["artifact"],
        "class-condensed.hpc": holos_tda.persistent_class_condensed(
            _condensed_cycle(), threshold=1.0
        )["artifact"],
        "class-points.hpc": holos_tda.persistent_class_points(
            _point_cycle(), threshold=1.1
        )["artifact"],
        "class-square.hpc": holos_tda.persistent_class_square(
            _square_cycle(), threshold=1.0
        )["artifact"],
        "coordinate.hph": holos_tda.persistent_circular_sparse(
            4, _cycle(), threshold=1.0
        )["artifact"],
        "coordinate-condensed.hph": holos_tda.persistent_circular_condensed(
            _condensed_cycle(), threshold=1.0
        )["artifact"],
        "coordinate-points.hph": holos_tda.persistent_circular_points(
            _point_cycle(), threshold=1.1
        )["artifact"],
        "coordinate-square.hph": holos_tda.persistent_circular_square(
            _square_cycle(), threshold=1.0
        )["artifact"],
    }
    for name, payload in artifacts.items():
        _check_artifact(tmp_path / name, payload)


@pytest.mark.parametrize(
    "produce", [holos_tda.persistent_class_sparse, holos_tda.persistent_circular_sparse]
)
def test_checked_source_keeps_isolates_and_edges_above_threshold(produce, tmp_path):
    def checked(vertex_count, diagonal):
        result = produce(vertex_count, _cycle(diagonal), threshold=1.0, modulus=47)
        rows = _check_artifact(tmp_path / "proof", result["artifact"], "--emit", "source")
        return result["class"]["id"], rows

    trusted = ["# vertex-count 5", "0 1 1", "0 2 2.5", "0 3 1", "1 2 1", "2 3 1"]
    class_id, rows = checked(5, 2.5)
    assert rows == trusted

    changed_id, changed = checked(5, 3.0)
    assert changed_id == class_id
    assert changed == [*trusted[:2], "0 2 3", *trusted[3:]]

    _, smaller = checked(4, 2.5)
    assert smaller == ["# vertex-count 4", *trusted[1:]]

    weight = math.nextafter(2.5, math.inf)
    _, adjacent = checked(5, weight)
    assert float(adjacent[2].split()[2]) == weight


def test_checked_cocycle_feeds_circular(tmp_path):
    ring = [0, 1, 2, 3, 7, 5, 6, 4]
    edges = [(u, ring[(i + d) % 8], d) for i, u in enumerate(ring) for d in (1, 2)]
    result = holos_tda.persistent_circular_sparse(8, edges, threshold=2.0, modulus=5)
    proof = tmp_path / "selected.hph"
    rows = _check_artifact(proof, result["artifact"], "--emit", "cocycle")
    assert rows == ["3 5 1", "5 7 4", "6 7 4"]

    graph = tmp_path / "graph.spr"
    cocycle = tmp_path / "class.cocycle"
    coordinate = tmp_path / "coordinate.hcc"
    phases = tmp_path / "phases.txt"
    source = _check_file(proof, "--emit", "source")
    graph.write_text("\n".join(source) + "\n")
    cocycle.write_text("\n".join(rows) + "\n")
    _produce(
        "circular", graph, cocycle, coordinate,
        "--format", "sparse", "--at", 2, "--modulus", 5, "--phases", phases,
    )
    _check_file(coordinate)
    original = phases.read_text()
    assert original == _run_checker(proof, "--emit", "phases")
    assert original == _run_checker(coordinate, "--emit", "phases")
    phases.write_text("0 0.5\n")
    assert original == _run_checker(coordinate, "--emit", "phases")


def test_checked_grid_source_rebuilds_the_same_family(tmp_path):
    graph = tmp_path / "graph.spr"
    proof = tmp_path / "family.hbp"
    copy = tmp_path / "rebuilt.hbp"
    graph.write_text("0 1 1\n1 2 1\n2 3 1\n0 3 1\n0 2 2.5\n")
    options = [
        "--format=sparse", "--vertex-count=5", "--modulus=5",
        "--scale=1", "--minimum-degree=0", "--class", "0", "0", "0",
        "--circular", "--tolerance=1e-6",
    ]
    _produce("bipersistence", graph, proof, *options)
    _reject_output(proof, "source")
    rows = _check_file(proof, "--emit", "source", "--max-tolerance", "1e-6")
    assert rows == ["# vertex-count 5", "0 1 1", "0 2 2.5", "0 3 1", "1 2 1", "2 3 1"]
    graph.write_text("\n".join(rows) + "\n")
    _produce("bipersistence", graph, copy, *options)
    assert proof.read_bytes() == copy.read_bytes()


def _check_phases(path, sidecar, roots, prefix=""):
    original = sidecar.read_text()
    assert _run_checker(path, "--emit", prefix + "phases") == original
    rows = original.splitlines()
    assert len(rows) == len(roots)
    tagged = _check_file(path, "--emit", prefix + "component-phases")
    assert len(tagged) == len(roots)
    for vertex, root in enumerate(roots):
        label, phase = rows[vertex].split()
        assert label == str(vertex)
        assert tagged[vertex] == f"{vertex} {root} {phase}"
    return rows


def test_component_phases_use_the_graph_at_the_representative_scale(tmp_path):
    points = tmp_path / "points.csv"
    points.write_text("0,0\n1,0\n1,1\n0,1\n10,10\n")
    proof = tmp_path / "selected.hsph"
    phases = tmp_path / "phases.txt"
    _produce(
        "persistent-circular", points, proof, "--space", 0, "--basis", 0,
        "--phases", phases,
    )
    rows = _check_phases(proof, phases, [0, 0, 0, 0, 4])
    assert rows[-1] == "4 0"

    # Shifting an isolated root preserves the residual but breaks the gauge.
    payload = bytearray(proof.read_bytes()[:-32])
    assert payload[-8:] == struct.pack(">d", 0.0)
    payload[-8:] = struct.pack(">d", 1.0)
    proof.write_bytes(payload + hashlib.sha256(payload).digest())
    _reject_output(proof, "phases", "component-phases")


def test_continuation_uses_the_components_of_each_state(tmp_path):
    square = "0,0\n1,0\n1,1\n0,1\n"
    source = tmp_path / "source.csv"
    target = tmp_path / "target.csv"
    source.write_text(square + "10,10\n")
    target.write_text(square + "2,0\n")
    cocycle = tmp_path / "class.cocycle"
    cocycle.write_text("0 1 1\n")
    proof = tmp_path / "coordinate.hcc"
    phases = tmp_path / "phases.txt"
    continued = tmp_path / "continued.txt"
    _produce(
        "circular", source, cocycle, proof, "--at", 1, "--modulus", 47,
        "--phases", phases, "--continue-to", target, "--continued-phases", continued,
    )
    first = _check_phases(proof, phases, [0, 0, 0, 0, 4])
    second = _check_phases(proof, continued, [0] * 5, "continued-")
    assert first[-1] != second[-1]

    # Negate the target coefficient before the eight-byte ambiguity count.
    payload = bytearray(proof.read_bytes()[:-32])
    payload[-9] = 47 - payload[-9]
    digest = hashlib.sha256(b"holos-circular-coordinate-v1" + payload).digest()
    proof.write_bytes(payload + digest)
    _reject_output(
        proof, "phases", "component-phases",
        "continued-phases", "continued-component-phases",
    )


def test_sparse_continuation_matches_the_checked_target_phases(tmp_path):
    result = holos_tda.circular_sparse(
        5, _cycle(), [(0, 1, 1)], 1.0, other_triplets=[*_cycle(), (1, 4, 1.0)]
    )
    assert result["continuation"] == "unique"
    rows = _check_artifact(
        tmp_path / "continued.hcc", result["artifact"], "--emit", "continued-component-phases"
    )
    actual = [(int(v), int(root), float(p)) for v, root, p in map(str.split, rows)]
    phases = result["continued_coordinate"]["phase"]
    assert actual == [(v, 0, p) for v, p in enumerate(phases)]


def test_only_a_unique_nonzero_continuation_has_target_phases(tmp_path):
    proof = tmp_path / "continuation.hcc"
    second_cycle = [(u + 4, v + 4, w) for u, v, w in _cycle()]
    source = _cycle() + second_cycle[:-1]
    for kind, target in [
        ("ambiguous", _cycle() + second_cycle),
        ("no_extension", _cycle(extra_edge=1.0)),
        ("no_nonzero_continuation", _cycle()[:-1]),
    ]:
        result = holos_tda.circular_sparse(
            8, source, [(0, 1, 1)], 1.0, other_triplets=target
        )
        assert result["continuation"] == kind
        rows = _check_artifact(proof, result["artifact"], "--emit", "phases")
        assert len(rows) == 8
        tagged = _check_file(proof, "--emit", "component-phases")
        assert tagged[4:] == [f"{v} 4 0" for v in range(4, 8)]
        _reject_output(proof, "continued-phases", "continued-component-phases")


def _check_record_selection(produce, selected, result, indexed, tmp_path):
    parameter = inspect.signature(produce).parameters["persistent_class"]
    assert parameter.kind is inspect.Parameter.KEYWORD_ONLY
    assert result["class"] == selected
    assert result == indexed
    _check_proof_rows(tmp_path / "selected", result)


def _check_proof_rows(path, result):
    cycle = _check_artifact(path, result["artifact"], "--emit", "cycle")
    assert cycle == [
        f"{edge['u']} {edge['v']} {edge['coefficient']}" for edge in result["cycle"]
    ]
    cocycle = _check_file(path, "--emit", "cocycle")
    assert cocycle == [f"{u} {v} {c}" for u, v, c in result["class"]["terms"]]
    if "coordinate" in result:
        phases = _check_file(path, "--emit", "phases")
        rows = [(int(v), float(p)) for v, p in map(str.split, phases)]
        assert rows == list(enumerate(result["coordinate"]["phase"]))


@pytest.mark.parametrize(
    "produce", [holos_tda.persistent_class_sparse, holos_tda.persistent_circular_sparse]
)
def test_sparse_record_selects_second_vector_in_second_group(produce, tmp_path):
    edges = [
        (offset + u, offset + v, birth)
        for offset, birth in [(0, 1.0), (4, 2.0), (8, 2.0)]
        for u, v, _ in _cycle()
    ]
    _, (_, first, selected) = holos_tda.rips_sparse_classes(12, edges, modulus=3)
    assert selected["group_id"] == first["group_id"]
    assert selected["basis_index"] == 1
    result = produce(12, edges, persistent_class=selected)
    indexed = produce(12, edges, modulus=3, space_index=1, basis_index=1)
    _check_record_selection(produce, selected, result, indexed, tmp_path)
    witness = holos_tda.verify_persistent_class(result["artifact"], sparse=(12, edges))
    summary = json.loads(_run_checker(tmp_path / "selected", "--emit", "class-json"))
    assert summary == {
        "format": "holos-checked-h1-v1",
        "vertex_count": 12, "edge_count": len(edges), "modulus": 3,
        "threshold": None, "birth": 2, "death": "inf", "scale": 2,
        "space_index": 1, "multiplicity": 2, "basis_index": 1,
        "group_id": selected["group_id"], "class_id": witness.class_id,
    }
    assert witness.space_index == summary["space_index"]

    _check_conflicting_selection(produce, edges, selected, first)


def _check_conflicting_selection(produce, edges, selected, first):
    for indices in ({"space_index": 1}, {"basis_index": 1}):
        with pytest.raises(ValueError, match="persistent_class"):
            produce(12, edges, persistent_class=selected, **indices)
    with pytest.raises(ValueError, match="modulus"):
        produce(12, edges, persistent_class=selected, modulus=47)
    mixed = selected | {"provenance": first["provenance"]}
    with pytest.raises(ValueError, match="identity differs"):
        produce(12, edges, persistent_class=mixed)


@pytest.mark.parametrize("by_record", [False, True])
def test_persistent_class_binds_finite_edges_above_threshold(by_record):
    edges = _cycle(extra_edge=1.5)
    _, (selected,) = holos_tda.rips_sparse_classes(4, edges, threshold=1.1)
    record = selected if by_record else None
    base = holos_tda.persistent_class_sparse(
        4, edges, threshold=1.1, persistent_class=record
    )
    changed = holos_tda.persistent_class_sparse(
        4, _cycle(extra_edge=2.5), threshold=1.1, persistent_class=record
    )

    assert base["class"]["modulus"] == 2
    assert base["class"]["scale"] == selected["scale"] == 1.1
    assert base["artifact"] != changed["artifact"]
    assert base["class"] == changed["class"]
    assert base["critical_pair"] == changed["critical_pair"]
    assert base["cycle"] == changed["cycle"]
    assert base["bounding_chain"] == changed["bounding_chain"]


def test_persistent_condensed_binds_finite_edges_above_threshold():
    base = holos_tda.persistent_class_condensed(
        _condensed_cycle(extra_diagonal=1.5), threshold=1.0
    )
    changed = holos_tda.persistent_class_condensed(
        _condensed_cycle(extra_diagonal=2.5), threshold=1.0
    )

    assert base["artifact"] != changed["artifact"]
    assert base["class"] == changed["class"]
    assert base["critical_pair"] == changed["critical_pair"]
    assert base["cycle"] == changed["cycle"]


def test_persistent_points_binds_finite_edges_above_threshold():
    base = holos_tda.persistent_class_points(_point_cycle(-1.0 / 3.0), threshold=1.1)
    changed = holos_tda.persistent_class_points(_point_cycle(-1.0 / 9.0), threshold=1.1)

    assert base["artifact"] != changed["artifact"]
    assert base["class"]["birth"] == changed["class"]["birth"]
    assert base["class"]["death"] == changed["class"]["death"]
    assert base["cycle"] == changed["cycle"]


def test_persistent_square_binds_finite_edges_above_threshold():
    base_matrix = _square_cycle(extra_diagonal=1.5)
    changed_matrix = _square_cycle(extra_diagonal=2.5)
    base = holos_tda.persistent_class_square(base_matrix, threshold=1.0)
    changed = holos_tda.persistent_class_square(changed_matrix, threshold=1.0)

    assert base["artifact"] != changed["artifact"]
    assert base["class"] == changed["class"]
    assert base["critical_pair"] == changed["critical_pair"]
    assert base["cycle"] == changed["cycle"]


@pytest.mark.parametrize(
    "data", ["7", b"7", bytearray(b"7"), [[7.0]], [1.0, 2.0], [-1.0], [-math.inf]]
)
def test_condensed_rejects_invalid_vectors(data):
    with pytest.raises(ValueError):
        holos_tda.rips_condensed(data)


def test_persistent_square_rejects_ragged_rows():
    distances = _square_cycle()
    distances[1].insert(0, distances[0].pop())
    with pytest.raises(ValueError):
        holos_tda.persistent_class_square(distances)


@pytest.mark.parametrize("weight", [math.nan, -math.inf, -1.0])
def test_persistent_square_rejects_invalid_distances_away_from_the_loop(weight):
    distances = _square_cycle()
    for row in distances:
        row.append(math.inf)
    distances.append([math.inf] * 4 + [0.0])
    distances[0][4] = distances[4][0] = weight
    with pytest.raises(ValueError):
        holos_tda.persistent_class_square(distances, threshold=1.0)


def test_dense_proofs_distinguish_absent_edges_from_edges_above_the_cutoff():
    distances = _square_cycle()
    distances[1][3] = distances[3][1] = math.inf
    upper = _condensed_cycle()
    upper[4] = math.inf
    for produce, data in (
        (holos_tda.persistent_class_square, distances),
        (holos_tda.persistent_class_condensed, upper),
    ):
        raw = produce(data, threshold=1.0)["artifact"]
        checked = holos_tda.verify_persistent_class(raw, sparse=(4, _cycle(2.0)))
        assert checked.interval == (1.0, math.inf)


def test_persistent_square_requires_symmetric_zero_diagonal():
    asymmetric = _square_cycle()
    asymmetric[1][0] = 2.0
    with pytest.raises(ValueError, match="not symmetric"):
        holos_tda.persistent_class_square(asymmetric, threshold=1.0)

    nonzero_diagonal = _square_cycle()
    nonzero_diagonal[0][0] = 1.0
    with pytest.raises(ValueError, match="diagonal"):
        holos_tda.persistent_class_square(nonzero_diagonal, threshold=1.0)


def test_persistent_square_checks_weights_before_symmetry():
    distances = _square_cycle()
    distances[1][0] = 2.0
    distances[3][2] = -1.0
    with pytest.raises(ValueError, match=r"distance at \(3, 2\)"):
        holos_tda.persistent_class_square(distances, threshold=1.0)


@pytest.mark.parametrize("row", ["011", b"011", bytearray(b"011")])
def test_text_rows_are_not_numeric_rows(row):
    with pytest.raises(ValueError):
        holos_tda.rips_points([row])
    with pytest.raises(ValueError):
        holos_tda.rips_sparse(64, [row])
    with pytest.raises(ValueError):
        holos_tda.circular_coordinates(_square_cycle(), [row], scale=1.0)


def test_text_rows_cannot_form_a_distance_matrix():
    with pytest.raises(ValueError):
        holos_tda.persistent_class_square(["0121", "1012", "2101", "1210"])


def _cycle(extra_edge=None):
    edges = [
        (0, 1, 1.0),
        (1, 2, 1.0),
        (2, 3, 1.0),
        (0, 3, 1.0),
    ]
    if extra_edge is not None:
        edges.append((0, 2, extra_edge))
    return edges


def _square_cycle(extra_diagonal=2.0):
    return [
        [0.0, 1.0, extra_diagonal, 1.0],
        [1.0, 0.0, 1.0, extra_diagonal],
        [extra_diagonal, 1.0, 0.0, 1.0],
        [1.0, extra_diagonal, 1.0, 0.0],
    ]


def test_point_and_distance_iterators_can_reuse_one_row():
    def reused(rows):
        buffer = []
        for row in rows:
            buffer[:] = row
            yield buffer

    points = [[0., 0.], [1., 0.], [1., 1.], [0., 1.]]
    assert holos_tda.rips_points(reused(points)) == holos_tda.rips_points(points)
    proof = holos_tda.persistent_class_square(reused(_square_cycle()))
    assert proof["artifact"] == holos_tda.persistent_class_square(_square_cycle())["artifact"]


def test_point_and_distance_iterators_can_reuse_one_scalar():
    class Cell:
        def __float__(self):
            return self.value

    def cells(row):
        cell = Cell()
        for value in row:
            cell.value = value
            yield cell

    points = [[0., 0.], [3., 4.]]
    assert holos_tda.rips_points(map(cells, points)) == holos_tda.rips_points(points)
    proof = holos_tda.persistent_class_square(map(cells, _square_cycle()))
    assert proof["artifact"] == holos_tda.persistent_class_square(_square_cycle())["artifact"]


def _condensed_cycle(extra_diagonal=2.0):
    return [1.0, extra_diagonal, 1.0, 1.0, extra_diagonal, 1.0]


def _point_cycle(first_coordinate=-1.0 / 3.0):
    second_coordinate = first_coordinate + 1.0
    third_coordinate = math.sqrt(-2.0 * first_coordinate * second_coordinate)
    return [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0 + first_coordinate, second_coordinate, third_coordinate],
        [0.0, 1.0, 0.0],
    ]


@pytest.mark.parametrize(
    ("produce", "data"),
    [
        (holos_tda.persistent_class_points, _point_cycle(0.0)),
        (holos_tda.persistent_circular_points, _point_cycle(0.0)),
        (holos_tda.persistent_class_condensed, _condensed_cycle(math.sqrt(2))),
        (holos_tda.persistent_circular_condensed, _condensed_cycle(math.sqrt(2))),
        (holos_tda.persistent_class_square, _square_cycle(math.sqrt(2))),
        (holos_tda.persistent_circular_square, _square_cycle(math.sqrt(2))),
    ],
)
def test_dense_record_uses_last_retained_edge(produce, data, tmp_path):
    _, (selected,) = holos_tda.rips_points_classes(
        _point_cycle(0.0), threshold=1.1, modulus=3
    )
    result = produce(data, threshold=1.1, persistent_class=selected)
    assert result["threshold"] == 1.0
    assert result["class"]["scale"] == selected["scale"] == 1.0
    indexed = produce(data, threshold=1.0, modulus=3)
    _check_record_selection(produce, selected, result, indexed, tmp_path)
    source = _check_artifact(tmp_path / "dense", result["artifact"], "--emit", "source")
    assert source == [
        "# vertex-count 4",
        "0 1 1",
        f"0 2 {math.sqrt(2)}",
        "0 3 1",
        "1 2 1",
        f"1 3 {math.sqrt(2)}",
        "2 3 1",
    ]


def test_dense_record_uses_enclosing_radius_and_keeps_death_chain(tmp_path):
    data = _condensed_cycle()
    data[4] = 3.0
    _, (selected,) = holos_tda.rips_condensed_classes(data)
    result = holos_tda.persistent_class_condensed(
        data, persistent_class=selected, modulus=2
    )
    assert result == holos_tda.persistent_class_condensed(data, threshold=2.0)
    indexed = holos_tda.persistent_class_condensed(data)
    assert indexed["threshold"] is None
    assert indexed["class"] == result["class"]
    assert result["threshold"] == 2.0
    assert result["critical_pair"]["death"]["value"] == 2.0
    assert result["bounding_chain"]
    _check_artifact(tmp_path / "finite.hpc", result["artifact"])


def test_mod_two_record_requires_supplied_lift(tmp_path):
    data = _condensed_cycle(math.inf)
    _, (selected,) = holos_tda.rips_condensed_classes(data)
    with pytest.raises(ValueError, match="odd prime"):
        holos_tda.persistent_circular_condensed(data, persistent_class=selected)
    result = holos_tda.persistent_circular_condensed(
        data, persistent_class=selected, integral_lift=selected["terms"]
    )
    assert result["class"] == selected
    _check_artifact(tmp_path / "lift.hph", result["artifact"])


def test_record_rejects_changed_active_edge_or_death():
    _, (selected,) = holos_tda.rips_condensed_classes(_condensed_cycle())
    changed = _square_cycle()
    changed[0][1] = changed[1][0] = 0.9
    with pytest.raises(ValueError, match="different active graph"):
        holos_tda.persistent_class_square(changed, persistent_class=selected)
    with pytest.raises(ValueError, match="group is absent"):
        holos_tda.persistent_class_square(_square_cycle(3.0), persistent_class=selected)
    with pytest.raises(ValueError, match="group is absent"):
        holos_tda.persistent_class_square(
            _square_cycle(), threshold=1.1, persistent_class=selected
        )


@pytest.mark.parametrize("threshold", [math.nan, -1.0, -0.0])
def test_record_rejects_invalid_threshold_before_adjustment(threshold):
    data = _condensed_cycle()
    _, (selected,) = holos_tda.rips_condensed_classes(data, threshold=1.1)
    with pytest.raises(ValueError, match="threshold"):
        holos_tda.persistent_class_condensed(
            data, threshold=threshold, persistent_class=selected
        )


def test_record_rejects_malformed_provenance_and_noncanonical_terms():
    edges = _cycle()
    _, (record,) = holos_tda.rips_sparse_classes(4, edges, modulus=3)
    (u, v, coefficient), *rest = record["terms"]
    for change in (
        {"provenance": {}},
        {"provenance": dict(record["provenance"], interval=(True, 1.0, None))},
        {"provenance": dict(record["provenance"], interval=(1, True, None))},
        {"essential": False},
        {"essential": 1},
        {
            "essential": False,
            "death": math.inf,
            "provenance": dict(
                record["provenance"],
                death=math.inf,
                interval=(1, record["birth"], math.inf),
            ),
        },
        {"provenance": dict(record["provenance"], active_graph_digest="00" * 32)},
        {"id": "00" * 32},
        {"group_id": "bad"},
        {"terms": [(v, u, 3 - coefficient), *rest]},
        {"terms": [(u, v, coefficient + 3), *rest]},
        {"terms": [(u, v, coefficient - 3), *rest]},
    ):
        with pytest.raises(ValueError):
            holos_tda.persistent_circular_sparse(
                4, edges, persistent_class=record | change
            )


def test_record_schema_requires_a_string():
    np = pytest.importorskip("numpy")
    edges = _cycle()
    _, (record,) = holos_tda.rips_sparse_classes(4, edges, modulus=3)
    source = record["provenance"]
    for schema in (np.ma.masked, np.array(source["schema"])):
        changed = dict(record, provenance=dict(source, schema=schema))
        with pytest.raises(ValueError, match="schema"):
            holos_tda.persistent_circular_sparse(4, edges, persistent_class=changed)


def test_infinite_threshold_keeps_a_surviving_class_reusable():
    edges = _cycle()
    _, (record,) = holos_tda.rips_sparse_classes(4, edges, modulus=3)
    proof = holos_tda.persistent_class_sparse(
        4, edges, threshold=math.inf, persistent_class=record
    )
    assert proof["threshold"] == math.inf
    assert proof["class"]["death"] is None


def test_selection_errors_distinguish_empty_and_out_of_range():
    with pytest.raises(ValueError, match="no H1 class"):
        holos_tda.persistent_class_sparse(3, [(0, 1, 1.0), (1, 2, 1.0)])
    with pytest.raises(ValueError, match="space 1 is out of range"):
        holos_tda.persistent_class_sparse(4, _cycle(), space_index=1)
    with pytest.raises(ValueError, match="basis index 2 is out of range"):
        holos_tda.persistent_class_sparse(4, _cycle(), basis_index=2)
    with pytest.raises(ValueError, match="space_index must be an integer"):
        holos_tda.persistent_class_sparse(4, _cycle(), space_index=0.5)


@pytest.mark.parametrize("wrong", [True, "1", 1.0])
def test_basis_selection_requires_an_integer_index(wrong):
    edges = _cycle() + [(u + 4, v + 4, w) for u, v, w in _cycle()]
    with pytest.raises(ValueError, match="basis_index must be an integer"):
        holos_tda.persistent_class_sparse(8, edges, basis_index=wrong)


def test_durations_and_arrays_cannot_select_a_basis_class():
    np = pytest.importorskip("numpy")
    edges = _cycle() + [(u + 4, v + 4, w) for u, v, w in _cycle()]
    triplets = np.array(edges, dtype=np.float64)
    for wrong in (np.timedelta64(1, "ns"), np.array(True), np.array(1)):
        with pytest.raises(ValueError, match="basis_index must be an integer"):
            holos_tda.persistent_class_sparse(8, triplets, basis_index=wrong)
    proof = holos_tda.persistent_class_sparse(8, triplets.tolist(), basis_index=np.int64(1))
    assert proof["class"]["basis_index"] == 1


def test_proof_scales_require_real_numbers():
    np = pytest.importorskip("numpy")
    for value in (np.timedelta64(1, "ns"), np.complex128(1 + 2j), np.array(True), True):
        with pytest.raises(ValueError, match="threshold"):
            holos_tda.persistent_class_sparse(4, _cycle(), threshold=value)
        with pytest.raises(ValueError, match="scale"):
            holos_tda.cohomology_space(4, _cycle(), 1, value)
        with pytest.raises(ValueError, match="grade"):
            holos_tda.compile_explicit_persistence([([0], value)])


def test_condensed_error_reports_the_scipy_position():
    data = _condensed_cycle()
    data[2] = math.nan
    with pytest.raises(ValueError, match=r"condensed index 2 for pair \(0, 3\)"):
        holos_tda.rips_condensed(data)


def test_circular_class_checks_terms_before_normalization():
    edges = _cycle()
    _, (record,) = holos_tda.rips_sparse_classes(4, edges, modulus=47)
    changed = [(u, v, 2 * c) for u, v, c in record["terms"]]
    forged = dict(record, terms=changed)
    with pytest.raises(ValueError, match="identifier is not canonical"):
        holos_tda.circular_sparse_class(4, edges, forged)
    raw = holos_tda.circular_sparse(4, edges, changed, record["scale"], modulus=47)
    assert raw == holos_tda.circular_sparse_class(4, edges, record)


def test_indexed_proofs_reuse_the_second_basis_vector():
    edges = _cycle() + [(u + 4, v + 4, w) for u, v, w in _cycle()]
    _, (first, second) = holos_tda.rips_sparse_classes(8, edges, modulus=3)
    proof = holos_tda.persistent_class_sparse(8, edges, modulus=3, basis_index=1)
    coordinate = holos_tda.persistent_circular_sparse(8, edges, modulus=3, basis_index=1)
    assert proof["class"] == coordinate["class"] == second
    assert proof["threshold"] is coordinate["threshold"] is None

    def replay(source, record):
        return holos_tda.persistent_circular_sparse(
            8, source, threshold=proof["threshold"], persistent_class=record
        )

    record = proof["class"]
    saved = json.loads(json.dumps(record))
    assert replay(edges, record) == coordinate
    assert replay(edges, saved) == coordinate
    assert holos_tda.persistent_class_sparse(
        8, edges, threshold=coordinate["threshold"], persistent_class=coordinate["class"]
    ) == proof

    with pytest.raises(ValueError, match="different active graph"):
        replay([(0, 1, 0.9), *edges[1:]], record)
    saved["provenance"]["class_digest"] = first["provenance"]["class_digest"]
    with pytest.raises(ValueError, match="identity differs"):
        replay(edges, saved)


@pytest.mark.parametrize(
    "produce",
    [holos_tda.persistent_class_condensed, holos_tda.persistent_circular_condensed],
)
def test_indexed_proof_replays_a_threshold_above_the_class_scale(produce):
    data = _condensed_cycle()
    data[4] = 3.0
    report = produce(data, threshold=2.0, modulus=3)
    assert report["class"]["scale"] < report["threshold"] == 2.0
    assert produce(
        data, threshold=report["threshold"], persistent_class=report["class"]
    ) == report


def test_replay_returns_the_verified_class_and_chains():
    result = holos_tda.persistent_class_points(_point_cycle(0.0), modulus=5)
    artifact = result["artifact"]
    checked = holos_tda.verify_persistent_class(artifact, points=_point_cycle(0.0))
    assert isinstance(checked, holos_tda.H1Witness)
    assert checked.artifact == artifact
    assert (checked.vertex_count, checked.edge_count) == (4, 6)
    assert checked.threshold is None
    assert checked.modulus == 5
    assert checked.interval == (1.0, math.sqrt(2.0))
    assert checked.multiplicity == 1
    _check_replay_identity(checked, result["class"])
    _check_replay_chains(checked, result)


def _check_replay_identity(checked, record):
    assert checked.class_id == record["id"]
    assert checked.group_id == record["group_id"]
    assert checked.basis_index == record["basis_index"]
    assert checked.scale == record["scale"]


def _check_replay_chains(checked, result):
    assert checked.birth_edge == tuple(result["critical_pair"]["birth"]["vertices"])
    assert checked.death_triangle == tuple(result["critical_pair"]["death"]["vertices"])
    assert checked.cycle == [
        (term["u"], term["v"], term["coefficient"]) for term in result["cycle"]
    ]
    assert checked.bounding_chain == [
        (*term["vertices"], term["coefficient"]) for term in result["bounding_chain"]
    ]
    assert checked.cocycle


def test_replayed_chains_are_independent_copies():
    raw = holos_tda.persistent_class_sparse(4, _cycle())["artifact"]
    checked = holos_tda.verify_persistent_class(raw)
    checked.cycle.clear()
    assert checked.cycle
    with pytest.raises(AttributeError):
        checked.basis_index = 1


def test_replay_checks_the_complete_labeled_graph():
    edges = _cycle(extra_edge=2.0)
    raw = holos_tda.persistent_class_sparse(5, edges, threshold=1.0)["artifact"]
    reversed_edges = [(v, u, w) for u, v, w in reversed(edges)]
    checked = holos_tda.verify_persistent_class(raw, sparse=(5, reversed_edges))
    assert checked.interval == (1.0, math.inf)
    assert checked.death_triangle is None
    assert checked.bounding_chain == []
    assert holos_tda.verify_persistent_class(raw).class_id == checked.class_id

    changed = _cycle(extra_edge=math.nextafter(2.0, math.inf))
    for source in [(5, changed), (4, edges), (5, edges[:-1]), (5, edges + edges[:1])]:
        with pytest.raises(ValueError):
            holos_tda.verify_persistent_class(raw, sparse=source)


def test_replay_rejects_a_different_inactive_diagonal():
    result = holos_tda.persistent_class_points(_point_cycle(), threshold=1.1)
    with pytest.raises(ValueError):
        holos_tda.verify_persistent_class(
            result["artifact"], points=_point_cycle(-1.0 / 9.0)
        )


def test_replay_rejects_malformed_artifacts_and_sources():
    raw = holos_tda.persistent_class_points(_point_cycle())["artifact"]
    for data in [raw[:-1], raw + b"\0", bytes([raw[0] ^ 1]) + raw[1:]]:
        with pytest.raises(ValueError):
            holos_tda.verify_persistent_class(data)
    with pytest.raises(TypeError):
        holos_tda.verify_persistent_class(128)
    with pytest.raises(ValueError, match="at most one"):
        holos_tda.verify_persistent_class(raw, points=[], sparse=(0, []))
    for invalid in [[], 5, (False, []), (-1, [])]:
        with pytest.raises(ValueError):
            holos_tda.verify_persistent_class(raw, sparse=invalid)


def test_replayed_phases_match_the_standalone_checker(tmp_path):
    edges = _cycle(extra_edge=2.5)
    raw = holos_tda.persistent_circular_sparse(5, edges, threshold=1.5)["artifact"]
    proof = holos_tda.verify_persistent_coordinate(raw, sparse=(5, edges))
    assert isinstance(proof, holos_tda.H1Coordinate)
    assert isinstance(proof, holos_tda.H1Witness)
    assert proof.artifact == raw
    lines = _check_artifact(tmp_path / "cycle.hsph", raw, "--emit", "component-phases")
    expected = [(i, r, v) for i, (r, v) in enumerate(zip(proof.component_roots, proof.phase))]
    assert [tuple(map(float, s.split())) for s in lines] == expected
    assert proof.component_roots == [0, 0, 0, 0, 4]
    assert proof.divisibility == 1
    assert proof.relative_residual <= proof.tolerance


def test_coordinate_replay_checks_the_outer_proof_and_full_source():
    raw = holos_tda.persistent_circular_sparse(5, _cycle(2.5), threshold=1.5)["artifact"]
    with pytest.raises(ValueError):
        holos_tda.verify_persistent_coordinate(raw, sparse=(5, _cycle(3.0)))
    with pytest.raises(ValueError):
        holos_tda.verify_persistent_class(raw[:-1])
    plain = holos_tda.persistent_class_sparse(5, _cycle())["artifact"]
    with pytest.raises(ValueError, match="coordinate"):
        holos_tda.verify_persistent_coordinate(plain)
