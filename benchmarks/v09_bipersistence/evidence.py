"""Parse producer reports and enforce the bipersistence evidence gates."""

from __future__ import annotations

import hashlib
import json
import re
import subprocess
from collections.abc import Iterable
from itertools import product
from pathlib import Path
from typing import Any

from .data import Edge, GraphCase
from .execution_support import require_success

EXPECTED_MODULUS = 47

PRODUCER_RE = re.compile(
    r"wrote degree-Rips H1 module with (?P<nodes>\d+) nodes, "
    r"(?P<covers>\d+) cover maps, (?P<rectangles>\d+) rectangle claims, "
    r"(?P<regions>\d+) connected-region claims, (?P<atlases>\d+) class atlases, "
    r"and (?P<circular>\d+) circular families"
)
CHECKER_RE = re.compile(
    r"verified degree-Rips H1 bipersistence over Z/(?P<modulus>\d+) "
    r"on (?P<vertices>\d+) vertices, (?P<edges>\d+) edges, "
    r"a (?P<scales>\d+) by (?P<densities>\d+) grid, "
    r"(?P<covers>\d+) cover maps, (?P<rectangles>\d+) rectangle claims, "
    r"(?P<regions>\d+) connected-region claims, "
    r"(?P<atlases>\d+) class atlases, and (?P<circular>\d+) circular families"
)
RESEARCH_RE = re.compile(
    r"kind=case family=bipersistence case=(?P<case>\S+) "
    r"producer_median_ns=(?P<producer>\d+) "
    r"checker_median_ns=(?P<checker>\d+) "
    r"artifact_bytes=(?P<bytes>\d+) (?P<work>.+)"
)


def parse_producer(stdout: str, name: str) -> dict[str, int]:
    """Parse the exact structural summary emitted by `holos`."""

    match = PRODUCER_RE.search(stdout)
    if match is None:
        raise RuntimeError(
            f"case {name}: could not parse holos producer summary: {stdout}"
        )
    return {key: int(value) for key, value in match.groupdict().items()}


def parse_checker(stdout: str, name: str) -> dict[str, int]:
    """Parse the independent checker summary."""

    match = CHECKER_RE.search(stdout)
    if match is None:
        raise RuntimeError(
            f"case {name}: could not parse holos-check summary: {stdout}"
        )
    return {key: int(value) for key, value in match.groupdict().items()}


def parse_report(path: Path, name: str) -> dict[str, Any]:
    """Read and identify one degree-Rips JSON report."""

    try:
        report = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as error:
        raise RuntimeError(f"case {name}: cannot read JSON report: {error}") from error
    if report.get("format") != "holos-degree-rips-report-v1":
        raise RuntimeError(f"case {name}: unexpected report format")
    return report


def parse_edges(rows: Iterable[str]) -> list[Edge]:
    """Read vertex labels and binary64 weights from sparse triplets."""

    edges = []
    for row in rows:
        try:
            u, v, weight = row.split()
            edges.append((int(u), int(v), float(weight)))
        except ValueError as error:
            raise RuntimeError(f"invalid source edge {row!r}") from error
    return edges


def validate_source(
    checker: Path, artifact: Path, vertices: int, edges: Iterable[Edge]
) -> None:
    """Compare the checked graph with the input, including isolated vertices."""

    completed = subprocess.run(
        [str(checker), str(artifact), "--emit", "source"],
        text=True,
        capture_output=True,
        check=False,
    )
    require_success(completed, "holos-check --emit source")
    header, _, rows = completed.stdout.partition("\n")
    if header != f"# vertex-count {vertices}":
        raise RuntimeError(f"{artifact.name} has the wrong source vertex count")
    if parse_edges(rows.splitlines()) != sorted(edges):
        raise RuntimeError(f"{artifact.name} source edges differ from the input")


def validate_evidence(
    case: GraphCase,
    producer: dict[str, int],
    checker: dict[str, int],
    report: dict[str, Any],
) -> None:
    """Check all frozen axes, counts, claims, and region coordinates."""

    claims = {
        "covers": case.expected_cover_maps,
        "rectangles": len(case.rectangles),
        "regions": len(case.regions),
        "atlases": int(case.class_selection is not None),
        "circular": int(case.circular),
    }
    _check_counts(case.name, "producer", producer, {"nodes": case.expected_nodes, **claims})
    source = {
        "modulus": EXPECTED_MODULUS,
        "vertices": case.vertex_count,
        "edges": len(case.edges),
        "scales": len(case.scales),
        "densities": len(case.minimum_degrees),
        **claims,
    }
    _check_counts(case.name, "checker", checker, source)
    validate_report_grid(case.name, report, case.scales, case.minimum_degrees)
    _validate_report_counts(case, report)
    _validate_report_regions(case, report)


def _check_counts(
    name: str, tool: str, observed: dict[str, int], expected: dict[str, int]
) -> None:
    for key, value in expected.items():
        if observed[key] != value:
            raise RuntimeError(
                f"case {name}: {tool} reported {key}={observed[key]}, expected {value}"
            )


def validate_report_grid(
    name: str,
    report: dict[str, Any],
    scales: tuple[float, ...],
    minimum_degrees: tuple[int, ...],
) -> None:
    """Check the field, axes, and order of the reported node ranks."""

    if report.get("modulus") != EXPECTED_MODULUS:
        raise RuntimeError(
            f"case {name}: report modulus differs from the frozen value "
            f"{EXPECTED_MODULUS}"
        )
    if report.get("scales") != list(scales):
        raise RuntimeError(f"case {name}: report scales differ from the frozen grid")
    if report.get("minimum_degrees") != list(minimum_degrees):
        raise RuntimeError(f"case {name}: report degrees differ from the frozen grid")
    grades = [
        (node.get("scale_index"), node.get("density_index"))
        for node in report.get("nodes", [])
    ]
    if grades != list(product(range(len(scales)), range(len(minimum_degrees)))):
        raise RuntimeError(f"case {name}: report nodes differ from the frozen grid")


def _validate_report_counts(case: GraphCase, report: dict[str, Any]) -> None:
    if len(report.get("rectangles", [])) != len(case.rectangles):
        raise RuntimeError(f"case {case.name}: report omitted rectangle ranks")
    if len(report.get("regions", [])) != len(case.regions):
        raise RuntimeError(f"case {case.name}: report omitted connected regions")
    if len(report.get("class_atlases", [])) != int(case.class_selection is not None):
        raise RuntimeError(f"case {case.name}: report omitted class atlases")
    if len(report.get("circular_families", [])) != int(case.circular):
        raise RuntimeError(f"case {case.name}: report omitted circular families")


def _validate_report_regions(case: GraphCase, report: dict[str, Any]) -> None:
    report_regions = {
        tuple(tuple(grade) for grade in region["grades"])
        for region in report.get("regions", [])
    }
    expected_regions = {tuple(sorted(grades)) for grades in case.regions}
    if report_regions != expected_regions:
        raise RuntimeError(f"case {case.name}: report region grades differ from input")


def reject_corruption(checker: Path, artifact: Path, directory: Path) -> bool:
    """Flip one bit in the last payload byte and require a digest error."""

    data = bytearray(artifact.read_bytes())
    if len(data) <= 32:
        raise RuntimeError("artifact is too short for a payload corruption test")
    data[-33] ^= 1
    corrupted = directory / "corrupted.holosbp"
    corrupted.write_bytes(data)
    completed = subprocess.run(
        [str(checker), str(corrupted)],
        text=True,
        capture_output=True,
        check=False,
    )
    require_rejection(completed, "holos proof: bipersistence artifact digest differs from its content")
    return True


def require_rejection(result: subprocess.CompletedProcess, expected: str) -> str:
    """Require the expected proof error and no output from a failed check."""
    message = result.stderr.strip()
    if result.returncode != 1 or result.stdout or message != expected:
        raise RuntimeError(
            f"expected {expected!r}, got exit code {result.returncode}, "
            f"stdout {result.stdout!r}, and stderr {result.stderr!r}"
        )
    return message


def sha256(path: Path) -> str:
    """Return the SHA-256 digest of one artifact or report."""

    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 16), b""):
            digest.update(block)
    return digest.hexdigest()
