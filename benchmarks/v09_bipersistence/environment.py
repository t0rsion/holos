"""Collect machine and build provenance for the bipersistence studies."""

from __future__ import annotations

import os
import shlex
import subprocess
from collections.abc import Iterable, Mapping, Sequence
from datetime import datetime, timezone
from pathlib import Path

from .evidence import sha256


def collect_environment(
    root: Path,
    binaries: Mapping[str, Path],
    affinity: str,
    cargo_command: str,
) -> dict[str, object]:
    """Collect build identity, machine details, and worktree state."""

    status = subprocess.run(
        ["git", "-C", str(root), "status", "--porcelain", "--untracked-files=all"],
        text=True,
        capture_output=True,
        check=True,
    ).stdout
    commit = subprocess.run(
        ["git", "-C", str(root), "rev-parse", "HEAD"],
        text=True,
        capture_output=True,
        check=True,
    ).stdout.strip()
    cargo_parts = shlex.split(cargo_command)
    cargo_version = _command_text([*cargo_parts, "--version"])
    rustc_parts = list(cargo_parts)
    if rustc_parts and rustc_parts[0].endswith("cargo"):
        rustc_parts[0] = rustc_parts[0][:-5] + "rustc"
    rustc_version = _command_text([*rustc_parts, "-V"])
    binary_data = {}
    for name, path in binaries.items():
        binary_data[name] = {
            "path": _relative_path(root, path),
            "sha256": sha256(path),
        }
    holos_version = _command_text([str(binaries["holos"]), "--version"])
    actual_affinity = _format_cpu_set(os.sched_getaffinity(0))
    return {
        "recorded_at": datetime.now(timezone.utc).replace(microsecond=0).isoformat(),
        "commit": commit,
        "tree_state": "dirty" if status else "clean",
        "cargo": cargo_version,
        "rustc": rustc_version,
        "cpu": _cpu_model(),
        "requested_affinity": affinity,
        "effective_affinity": actual_affinity,
        "binaries": binary_data,
        "holos_version": holos_version,
    }


def _command_text(command: Sequence[str]) -> str:
    completed = subprocess.run(command, text=True, capture_output=True, check=True)
    return " ".join(completed.stdout.strip().splitlines())


def _relative_path(root: Path, path: Path) -> str:
    try:
        return path.resolve().relative_to(root.resolve()).as_posix()
    except ValueError:
        return path.name


def _cpu_model() -> str:
    try:
        for line in Path("/proc/cpuinfo").read_text(encoding="utf-8").splitlines():
            if line.lower().startswith("model name"):
                return line.split(":", 1)[1].strip()
    except (OSError, IndexError):
        pass
    return "unknown"


def _format_cpu_set(cpus: Iterable[int]) -> str:
    values = sorted(set(cpus))
    if not values:
        return "empty"
    ranges = []
    start = previous = values[0]
    for value in values[1:]:
        if value == previous + 1:
            previous = value
            continue
        ranges.append(_format_range(start, previous))
        start = previous = value
    ranges.append(_format_range(start, previous))
    return ",".join(ranges)


def _format_range(start: int, end: int) -> str:
    return str(start) if start == end else f"{start}-{end}"
