"""Check Torch proofs with holos-check and replay CLI proofs on the saved inputs."""

from math import inf, nextafter

import pytest
import torch

import holos_tda.torch as ht
from persistent import _check_artifact, _check_file, _produce


def _check_and_rebuild(tmp_path, witness, coordinate):
    assert witness.class_id == coordinate.class_id
    plain = tmp_path / "loop.hspc"
    rows = _check_artifact(plain, witness.artifact, "--emit", "cycle")
    assert [tuple(map(int, row.split())) for row in rows] == witness.cycle
    path = tmp_path / "loop.hsph"
    rows = _check_artifact(path, coordinate.artifact, "--emit", "component-phases")
    actual = [(int(v), (int(root), float(p))) for v, root, p in map(str.split, rows)]
    assert actual == list(enumerate(zip(coordinate.component_roots, coordinate.phase)))

    graph = tmp_path / "source.spr"
    source = _check_file(path, "--emit", "source")
    assert source == _check_file(plain, "--emit", "source")
    assert source[0] == f"# vertex-count {witness.vertex_count}"
    graph.write_text("\n".join(source) + "\n")
    options = [
        "--format=sparse", "--vertex-count", witness.vertex_count,
        "--threshold", witness.threshold, "--modulus", witness.modulus,
        "--space=0", "--basis=0",
    ]
    proof = tmp_path / "rebuilt.hspc"
    phases = tmp_path / "rebuilt.hsph"
    _produce("persistent-class", graph, proof, *options)
    _produce("persistent-circular", graph, phases, *options, "--tolerance=1e-11")
    return proof.read_bytes(), phases.read_bytes()


def test_sparse_proofs_keep_isolates_and_inactive_weights(tmp_path):
    index = torch.tensor([[0, 1, 2, 3, 0], [1, 2, 3, 0, 2]])
    weights = torch.arange(1, 6, dtype=torch.float64, requires_grad=True)
    options = dict(threshold=4.5, modulus=47, keep_source=True)
    diagram = ht.rips_sparse(5, index, weights, **options)
    row = torch.where(diagram.bars[:, 0] == 1)[0][0]
    with torch.no_grad():
        weights[-1] = nextafter(5.0, inf)
    witness = diagram.h1_witness(row)
    coordinate = diagram.h1_coordinate(row)
    assert coordinate.component_roots == [0, 0, 0, 0, 4]
    proof, phases = _check_and_rebuild(tmp_path, witness, coordinate)
    assert diagram.h1_witness(row, artifact=proof).cycle == witness.cycle
    assert diagram.h1_coordinate(row, artifact=phases).phase == coordinate.phase

    changed = ht.rips_sparse(5, index, weights, **options)
    assert torch.equal(changed.bars, diagram.bars)
    with pytest.raises(ValueError, match="checked source"):
        changed.h1_coordinate(row, artifact=phases)


def test_point_proofs_bind_the_labels_of_the_selected_sample(tmp_path):
    points = torch.tensor([[0., 0.], [4., 0.], [4., 3.], [0., 3.5]])
    clouds = torch.stack([points.flip(0), points]).requires_grad_()
    batch = ht.rips_points_batch(clouds, modulus=47, keep_source=True)
    row = batch.lifetime_rows(1)[1, 0]
    assert torch.equal(batch[0].bars[row], batch[1].bars[row])
    witness = batch.h1_witness(1, row)
    coordinate = batch.h1_coordinate(1, row)
    proof, phases = _check_and_rebuild(tmp_path, witness, coordinate)
    for saved in (batch, batch.native):
        assert saved.h1_witness(1, row, artifact=proof).class_id == witness.class_id
        checked = saved.h1_coordinate(1, row, artifact=phases)
        assert checked.phase == coordinate.phase
        assert checked.tolerance == 1e-11
        with pytest.raises(ValueError, match="checked source"):
            saved.h1_witness(0, row, artifact=proof)
