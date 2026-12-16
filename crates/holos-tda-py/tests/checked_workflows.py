"""Smoke-test Python artifacts with the independent ``holos-check`` binary."""

import os
from pathlib import Path
import subprocess
import tempfile

import holos_tda
from holos_tda.bipersistence import (
    degree_rips_bipersistence,
    reopen_bipersistence_artifact,
)


def run():
    checker = _checker_path()
    cycle = [
        (0, 1, 1.0),
        (1, 2, 1.0),
        (2, 3, 1.0),
        (0, 3, 1.0),
    ]

    with tempfile.TemporaryDirectory(prefix="holos-checked-") as directory:
        root = Path(directory)
        _, classes = holos_tda.rips_sparse_classes(4, cycle, modulus=47)
        circular = holos_tda.circular_sparse_class(4, cycle, classes[0])
        _write(root / "coordinate.hcc", circular["artifact"])
        _check(checker, root / "coordinate.hcc")

        _, mod_two_classes = holos_tda.rips_sparse_classes(4, cycle, modulus=2)
        supplied = holos_tda.circular_sparse_class(
            4,
            cycle,
            mod_two_classes[0],
            integral_lift=mod_two_classes[0]["terms"],
        )
        _write(root / "coordinate-supplied.hcc", supplied["artifact"])
        _check(checker, root / "coordinate-supplied.hcc")

        module = degree_rips_bipersistence(
            4,
            cycle,
            scales=[1.0],
            minimum_degrees=[2, 0],
            modulus=47,
        )
        module.record_rectangle((0, 0), (0, 1))
        module.record_class_atlas((0, 0), [(0, 1)])
        module.record_circular_family((0, 0), [(0, 1)])
        saved = root / "module.hbp"
        _write(saved, module.artifact)
        _check(checker, saved)

        reopened = reopen_bipersistence_artifact(saved.read_bytes())
        reopened.record_region([(0, 0), (0, 1)])
        _write(root / "extended.hbp", reopened.artifact)
        _check(checker, root / "extended.hbp")

        simplices = [([v], 0.0) for v in range(3)]
        simplices.extend(([u, v], 1.0) for u, v in ((0, 1), (0, 2), (1, 2)))
        proof = holos_tda.compile_explicit_persistence(simplices, max_dim=1, modulus=3)
        path = root / "triangle-boundary.hexp"
        _write(path, proof["artifact"])
        _check(checker, path)


def _checker_path():
    value = os.environ.get("HOLOS_CHECK_BIN")
    if not value:
        raise RuntimeError("checked_workflows.py requires HOLOS_CHECK_BIN")
    checker = Path(value)
    if not checker.is_file() or not os.access(checker, os.X_OK):
        raise RuntimeError(f"HOLOS_CHECK_BIN is not an executable file: {checker}")
    return checker


def _write(path, data):
    path.write_bytes(bytes(data))


def _check(checker, artifact):
    result = _run(checker, artifact)
    if result.returncode:
        raise AssertionError(
            f"{checker} rejected {artifact.name}:\n{result.stdout}\n{result.stderr}"
        )


def _run(checker, artifact):
    return subprocess.run(
        [os.fspath(checker), os.fspath(artifact)],
        check=False,
        capture_output=True,
        text=True,
        env=os.environ.copy(),
    )


if __name__ == "__main__":
    run()
