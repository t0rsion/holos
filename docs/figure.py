#!/usr/bin/env python3
"""Draw docs/figure.png.

Usage: python docs/figure.py

The left panel is the persistence diagram of a noisy figure-eight point
cloud (fixed seed). The right panel is the cloud with the representative
cycle of the longest H1 bar. The cycle comes from `holos_tda.rips_cycles`.
Requires holos_tda, numpy, and matplotlib.
"""

import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection
from holos_tda import rips_cycles

SEED = 7
POINTS = 140
NOISE = 0.05
THRESHOLD = 2.0
INK = "#333333"
GRAY = "#9a9a9a"
ACCENT = "#c0392b"


def figure_eight(rng):
    """Two unit circles tangent at the origin, with Gaussian noise."""
    angle = rng.uniform(0.0, 2.0 * math.pi, POINTS)
    center = np.where(np.arange(POINTS) % 2 == 0, -1.0, 1.0)
    cloud = np.column_stack([center + np.cos(angle), np.sin(angle)])
    return cloud + rng.normal(0.0, NOISE, cloud.shape)


def draw_diagram(ax, diagram, longest):
    ax.plot([0, THRESHOLD], [0, THRESHOLD], color=GRAY, linewidth=0.8)
    ax.axhline(THRESHOLD, color=GRAY, linewidth=0.8, linestyle="--", label="threshold")
    for dim, marker, face, label in ((0, "o", "none", "H0"), (1, "o", INK, "H1")):
        bars = [(b, min(d, THRESHOLD)) for k, b, d in diagram if k == dim]
        ax.scatter(*zip(*bars), s=14, marker=marker, facecolors=face, edgecolors=INK,
                   linewidths=0.8, label=label)
    birth, death = longest
    ax.scatter([birth], [min(death, THRESHOLD)], s=90, facecolors="none", edgecolors=ACCENT,
               linewidths=1.5, label="longest H1 bar")
    ax.set_xlabel("birth")
    ax.set_ylabel("death")
    ax.set_xlim(-0.05, THRESHOLD)
    ax.set_ylim(-0.05, THRESHOLD + 0.1)
    ax.set_aspect("equal")
    ax.legend(frameon=False, loc="lower right", fontsize=8)


def draw_cycle(ax, cloud, cycle):
    ax.scatter(cloud[:, 0], cloud[:, 1], s=10, color=GRAY, zorder=1)
    segments = [(cloud[u], cloud[v]) for u, v, _ in cycle]
    ax.add_collection(LineCollection(segments, colors=ACCENT, linewidths=1.6, zorder=2))
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.set_aspect("equal")


def main():
    cloud = figure_eight(np.random.default_rng(SEED))
    diagram, cycles = rips_cycles(cloud, max_dim=1, threshold=THRESHOLD)
    h1 = [(b, d) for dim, b, d in diagram if dim == 1]
    best = max(range(len(h1)), key=lambda k: h1[k][1] - h1[k][0])

    fig, (left, right) = plt.subplots(1, 2, figsize=(9, 4.2), constrained_layout=True)
    draw_diagram(left, diagram, h1[best])
    draw_cycle(right, cloud, cycles[best])

    out = Path(__file__).resolve().parent
    fig.savefig(out / "figure.png", dpi=200, metadata={"Software": None})


if __name__ == "__main__":
    main()
