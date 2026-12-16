"""Shared timing and subprocess helpers for the bipersistence runners."""

from __future__ import annotations

import subprocess
from collections.abc import Sequence


def median_upper(values: Sequence[int]) -> int:
    """Return the upper middle value from a nonempty run sample."""

    if not values:
        raise ValueError("cannot summarize an empty run sample")
    return sorted(values)[len(values) // 2]


def maximum(values: Sequence[int]) -> int:
    """Return the largest value from a nonempty run sample."""

    if not values:
        raise ValueError("cannot summarize an empty run sample")
    return max(values)


def require_success(
    completed: subprocess.CompletedProcess[str], label: str
) -> None:
    """Raise an error when a subprocess exits unsuccessfully."""

    if completed.returncode == 0:
        return
    raise RuntimeError(
        f"{label} failed with exit code {completed.returncode}: "
        f"{completed.stdout}\n{completed.stderr}".strip()
    )
