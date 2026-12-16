"""Run the examples against the installed package and read back the results."""

import json
from math import inf, nextafter, sqrt
import os
from pathlib import Path
import subprocess
from xml.etree import ElementTree

import numpy as np
import pytest
import torch

import holos_tda as h

import digit_loops
import learn_phase
import trace_loss


@pytest.fixture
def emit():
    checker = Path(os.environ["HOLOS_CHECK_BIN"]).resolve(strict=True)

    def run(path, mode):
        return subprocess.check_output([checker, path, "--emit", mode], text=True)

    return run


def check_class(emit, path, proof):
    summary = json.loads(emit(path, "class-json"))
    assert (summary["birth"], summary["death"]) == proof.interval
    for key in (
        "class_id", "group_id", "space_index", "basis_index", "multiplicity",
        "modulus", "threshold", "vertex_count", "edge_count",
    ):
        assert summary[key] == getattr(proof, key)


def check_inactive_edge(emit, path, proof):
    header, *rows = emit(path, "source").splitlines()
    assert header == "# vertex-count 8"
    edges = [(int(i), int(j), float(w)) for i, j, w in map(str.split, rows)]
    assert len(edges) == 28
    raw = proof.artifact
    assert h.verify_persistent_class(raw, sparse=(8, edges)).class_id == proof.class_id
    index = next(i for i, edge in enumerate(edges) if edge[2] > proof.threshold)
    u, v, weight = edges[index]
    edges[index] = u, v, nextafter(weight, inf)
    with pytest.raises(ValueError, match="checked source"):
        h.verify_persistent_class(raw, sparse=(8, edges))


def test_trace_loss(tmp_path, monkeypatch, emit):
    monkeypatch.chdir(tmp_path)
    clouds, batch = trace_loss.main()
    row, other = batch.lifetime_rows(2)[1]
    assert row != other
    interval = batch.h1_interval(1, row)
    assert interval == batch.h1_interval(1, other) == h.H1Interval(0, 1, sqrt(2), 2)

    points = clouds[1]
    (a, b), (u, v) = batch[1].edges[row].tolist()
    birth = torch.dist(points[a], points[b])
    death = torch.dist(points[u], points[v])
    expected, = torch.autograd.grad((birth - death) / len(clouds), points)
    torch.testing.assert_close(clouds.grad[1], expected)

    path = tmp_path / "loss.hspc"
    raw = path.read_bytes()
    proof = h.verify_persistent_class(raw, points=points.detach().numpy())
    assert (proof.modulus, proof.threshold, proof.basis_index) == (47, 2, 1)
    assert batch.h1_witness(1, other, basis_index=1, artifact=raw).class_id == proof.class_id
    check_class(emit, path, proof)
    check_inactive_edge(emit, path, proof)
    with pytest.raises(ValueError, match="checked source"):
        h.verify_persistent_class(raw, points=clouds[0].detach().numpy())


def test_digit_cycle(tmp_path, monkeypatch, emit):
    monkeypatch.chdir(tmp_path)
    index = digit_loops.main()
    points = np.argwhere(digit_loops.load_digits().images[index] > 8)
    path = tmp_path / "digit.hspc"
    proof = h.verify_persistent_class(path.read_bytes(), points=points)
    check_class(emit, path, proof)
    assert proof.multiplicity == 1
    image = ElementTree.parse(tmp_path / "digit.svg")
    assert len(image.findall("{*}line")) == len(proof.cycle) > 0


def test_learned_phase(tmp_path, monkeypatch, emit):
    monkeypatch.chdir(tmp_path)
    learn_phase.main()
    for name in ("drift", "shuffled"):
        path = tmp_path / f"{name}.hsph"
        with np.load(tmp_path / f"{name}.npz") as data:
            points = torch.from_numpy(data["points"])
            theta = torch.from_numpy(data["theta"])
        proof = h.verify_persistent_coordinate(path.read_bytes(), points=points.numpy())
        check_class(emit, path, proof)
        winding, factor = learn_phase.phase_at_birth(proof, points, theta)
        assert winding != 0 and factor == winding
        assert learn_phase.alignment(proof.phase, theta) > 0.9
        assert len(proof.phase) == 54
        assert len(set(proof.component_roots)) == 1
        assert proof.divisibility == 1


def test_neighbor_error_excludes_nearby_times_and_uses_degrees():
    clean = torch.tensor([[[1., 0.]] * 10 + [[-1., 0.]] * 10])
    assert learn_phase.neighbor_error(clean, clean).item() == pytest.approx(180.0)


def test_phase_winding_on_one_cycle_can_miss_a_second_loop():
    theta = torch.arange(8, dtype=torch.float64) * (torch.pi / 4)
    zero = torch.zeros_like(theta)
    ring = torch.stack((theta.cos(), theta.sin(), zero), dim=1)
    points = torch.cat((ring, ring + torch.tensor([0., 0., 4.])))
    batch = h.rips_points_batch([points.numpy()], modulus=47, keep_source=True)
    proof = batch.h1_witness(0, batch.lifetime_rows(1)[0, 0], basis_index=0)

    def compare(first, second):
        return learn_phase.phase_at_birth(proof, points, torch.cat((first, second)))

    assert compare(theta, zero) == (1, 1)
    unwrapped = theta.clone()
    unwrapped[0] += 4 * torch.pi
    assert compare(unwrapped, zero) == (1, 1)
    assert compare(theta, theta) == (1, None)
    assert compare(zero, zero) == (0, 0)
    theta[1] = torch.pi
    with pytest.raises(ValueError, match="phase gaps"):
        compare(theta, zero)


def test_a_nonzero_class_factor_can_hide_a_second_turn():
    theta = torch.arange(16, dtype=torch.float64) * (torch.pi / 8)
    ring = torch.stack((theta.cos(), theta.sin()), dim=1)
    batch = h.rips_points_batch([ring.numpy()], modulus=47, keep_source=True)
    checked = batch.h1_coordinate(0, batch.lifetime_rows(1)[0, 0])
    once, factor = learn_phase.phase_at_birth(checked, ring, theta)
    twice, doubled = learn_phase.phase_at_birth(checked, ring, 2 * theta)
    assert once == factor != 0
    assert twice == doubled == 2 * once % checked.modulus
    assert learn_phase.alignment(checked.phase, theta) > 0.99
    assert learn_phase.alignment(checked.phase, 2 * theta) < 0.01
