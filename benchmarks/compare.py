#!/usr/bin/env python3
"""Cross-tool benchmark job: holos, ripser, giotto-ph, and ripser.py.

Runs a pinned corpus of seeded point clouds through each tool and writes one
markdown record. The holos CLI at one thread is the reference. Every other
run must produce the same diagram, or its row is marked INVALID. A row that
loses on time stays in the table. The record holds numbers and ratios to
ripser at one thread, and no summary claim.

Inputs. The holos CLI and the ripser binary read the same file: a
lower-distance file, or "i j d" triplets for the sparse entry. The Python
tools read the point cloud and compute distances inside the call (float32 in
ripser.py and giotto-ph, float64 in holos). On the sparse entry they read the
same triplets as the binaries, and ripser.py is skipped.

Time. The time of a run is the wall time of its whole process, from start to
exit. It includes reading the input and, for Python tools, importing the
package. The Python tools also report the time of the call alone, in its own
column. Each arm runs one warm-up and then --reps timed runs. Peak RSS is
the child's ru_maxrss from wait4. Memory inherited from the parent before
exec can mask differences between small runs.

Diagram rule. Bars are compared as multisets per dimension. Two endpoints
match when |x - y| <= 1e-5 * max(1, |x|, |y|), and infinite endpoints must
both be infinite. ripser prints six significant digits, so its rounding error
reaches 5e-6 for values near 1. The float32 distances of ripser.py and
giotto-ph add less than that. Matching starts with a greedy pass over sorted
bars. If a bar has no free match, the search can reassign earlier pairs.
Every input in this corpus has at least one H0 bar.

Machine rules. This script never pins CPUs and never starts more threads
than --threads asks for. The caller pins it and fixes the numerical
libraries to one thread:

  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \\
  NUMEXPR_NUM_THREADS=1 taskset -c 0-3,12-15 benchmarks/compare.py

The record states the affinity and those variables. This script needs only
the standard library. The Python arms need numpy, and scipy for sparse
input, in the interpreter named by --python.
"""

import argparse
import hashlib
import json
import math
import os
import random
import re
import shlex
import statistics
import subprocess
import sys
import tempfile
import threading
import time
from collections import deque
from datetime import datetime, timezone
from pathlib import Path
from typing import NamedTuple

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
THREAD_VARS = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS")
TOLERANCE = 1e-5


class Entry(NamedTuple):
    """One corpus entry. The threshold is tau times the enclosing radius."""

    name: str
    family: str
    n: int
    dim: int
    seed: int
    max_dim: int
    modulus: int
    tau: float
    fmt: str = "lower-distance"


CORPUS = (
    Entry("cube-n1500", "cube", 1500, 3, 11, 1, 2, 1.0),
    Entry("sphere-n1500", "sphere", 1500, 3, 12, 1, 2, 1.0),
    Entry("torus-n1200", "torus", 1200, 3, 13, 1, 2, 1.0),
    Entry("clusters-n2000", "clusters", 2000, 3, 14, 1, 2, 1.0),
    Entry("cube-d5-n1000", "cube", 1000, 5, 15, 1, 2, 1.0),
    Entry("sphere-h2-n700", "sphere", 700, 3, 16, 2, 2, 0.6),
    Entry("torus-z3-n1000", "torus", 1000, 3, 17, 1, 3, 1.0),
    Entry("cube-sparse-n2000", "cube", 2000, 3, 18, 1, 2, 0.25, "sparse"),
)

TOOLS = {
    "holos": "holos",
    "ripser": "ripser",
    "holos-py": "holos_tda.ripser",
    "gph": "giotto-ph",
    "ripserpy": "ripser.py",
}
PYTHON_MODULES = {"holos-py": "holos_tda", "gph": "gph", "ripserpy": "ripser"}
PACKAGE_LABELS = {
    "python": "Python", "numpy": "numpy", "scipy": "scipy", "holos_tda": "holos-tda",
    "gph": "giotto-ph", "ripser": "ripser.py",
}
PROBE = """
import importlib, importlib.metadata as md, json, sys
out = {"python": sys.version.split()[0]}
for mod, dist in (("numpy", "numpy"), ("scipy", "scipy"), ("holos_tda", "holos-tda"),
                  ("gph", "giotto-ph"), ("ripser", "ripser")):
    try:
        importlib.import_module(mod)
        out[mod] = md.version(dist)
    except Exception:
        out[mod] = None
print(json.dumps(out))
"""


def show(cmd):
    """A command line for the record: no binary directory, no repo prefix."""
    words = [os.path.basename(cmd[0])] + cmd[1:]
    return " ".join(shlex.quote(w) for w in words).replace(f"{ROOT}/", "")


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def capture(cmd):
    try:
        return subprocess.run(cmd, capture_output=True, text=True, check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def write_sparse(cloud, tau, main):
    """Write the sparse input of a cloud. Return the enclosing radius, threshold, and edge count."""
    script = str(HERE / "densify_to_sparse.py")
    out = subprocess.run(
        [sys.executable, script, str(cloud), repr(tau), str(main)],
        check=True, capture_output=True, text=True,
    ).stdout
    info = dict(field.split("=") for field in out.split())
    return float(info["enclosing_radius"]), float(info["threshold"]), int(info["edges"])


def write_lower(pts, main):
    """Write the lower-distance file of a cloud. Return the enclosing radius."""
    rowmax = [0.0] * len(pts)
    with open(main, "w") as f:
        for i in range(1, len(pts)):
            row = [math.dist(pts[i], pts[j]) for j in range(i)]
            f.write(" ".join(map(repr, row)) + "\n")
            rowmax[i] = max(rowmax[i], max(row))
            for j, d in enumerate(row):
                rowmax[j] = max(rowmax[j], d)
    return min(rowmax)


def prepare(entry, data):
    """Write the cloud and the tool input of an entry. Return their metadata."""
    sys.path.insert(0, str(HERE))
    import gen_cloud

    stem = data / entry.name
    cloud = stem.with_suffix(".csv")
    main = stem.with_suffix(".sparse" if entry.fmt == "sparse" else ".lower")
    meta_path = stem.with_suffix(".json")
    data.mkdir(parents=True, exist_ok=True)
    pts = gen_cloud.FAMILIES[entry.family](random.Random(entry.seed), entry.n, entry.dim)
    cloud.write_text("".join(",".join(repr(x) for x in p) + "\n" for p in pts))
    if entry.fmt == "sparse":
        radius, threshold, edges = write_sparse(cloud, entry.tau, main)
    else:
        radius, edges = write_lower(pts, main), None
        threshold = entry.tau * radius
    meta = {
        "spec": entry._asdict(), "radius": radius, "threshold": threshold, "edges": edges,
        "cloud": str(cloud), "cloud_sha256": sha256(cloud),
        "input": str(main), "input_sha256": sha256(main),
    }
    meta_path.write_text(json.dumps(meta))
    return meta


def command(tool, entry, meta, threads, bins, python):
    """The command line of one arm. In a dry run the threshold is a placeholder."""
    thr = meta["threshold"]
    if tool in ("holos", "ripser"):
        flags = ["--format", entry.fmt, "--dim", str(entry.max_dim),
                 "--threshold", repr(thr) if isinstance(thr, float) else thr]
        if tool == "holos":
            return [bins["holos"], meta["input"], *flags, "--modulus", str(entry.modulus),
                    "--threads", str(threads)]
        if entry.modulus != 2:
            return [bins["ripser-coeff"], *flags, "--modulus", str(entry.modulus), meta["input"]]
        return [bins["ripser"], *flags, meta["input"]]
    sparse = entry.fmt == "sparse"
    spec = {
        "tool": tool, "kind": "sparse" if sparse else "points",
        "input": meta["input"] if sparse else meta["cloud"],
        "max_dim": entry.max_dim, "modulus": entry.modulus, "threshold": thr, "threads": threads,
    }
    return [python, str(HERE / "compare.py"), "--child", json.dumps(spec)]


def missing_modules(tool, entry, probe):
    """The modules the Python arm of a tool needs that the probe could not import."""
    needs = ["numpy", PYTHON_MODULES[tool]] + (["scipy"] if entry.fmt == "sparse" else [])
    return [m for m in needs if not probe.get(m)]


def skip_reason(tool, entry, bins, probe):
    if tool == "ripser":
        key = "ripser-coeff" if entry.modulus != 2 else "ripser"
        return "" if bins[key] else f"no {key} binary"
    if tool in PYTHON_MODULES and probe is not None:
        if missing := missing_modules(tool, entry, probe):
            return f"{', '.join(missing)} not importable"
    if tool == "ripserpy" and entry.fmt == "sparse":
        return "sparse input is not used with ripser.py"
    return ""


def child(spec):
    """Run one Python tool on a spec. Print the diagram and the call time as JSON."""
    import numpy as np

    if spec["kind"] == "sparse":
        from scipy.sparse import coo_matrix

        rows, cols, vals = [], [], []
        with open(spec["input"]) as f:
            for line in f:
                i, j, d = line.split()
                rows.append(int(i))
                cols.append(int(j))
                vals.append(float(d))
        size = max(max(rows), max(cols)) + 1
        data = coo_matrix((vals, (rows, cols)), shape=(size, size))
        metric = "precomputed"
    else:
        data = np.loadtxt(spec["input"], delimiter=",", ndmin=2)
        metric = "euclidean"
    kw = {"maxdim": spec["max_dim"], "thresh": spec["threshold"], "coeff": spec["modulus"], "metric": metric}
    if spec["tool"] == "gph":
        from gph import ripser_parallel

        call = lambda: ripser_parallel(data, n_threads=spec["threads"], **kw)  # noqa: E731
    elif spec["tool"] == "ripserpy":
        from ripser import ripser

        call = lambda: ripser(data, **kw)  # noqa: E731
    else:
        from holos_tda import ripser

        call = lambda: ripser(data, **kw)  # noqa: E731
    start = time.perf_counter_ns()
    dgms = call()["dgms"]
    call_s = (time.perf_counter_ns() - start) / 1e9
    print(json.dumps({"call_s": call_s, "dgms": {str(d): np.asarray(a).tolist() for d, a in enumerate(dgms)}}))


def run_once(cmd, timeout):
    """Run a command. Return wall seconds, peak RSS in KiB, exit code, stdout, and stderr."""
    with tempfile.TemporaryFile() as out, tempfile.TemporaryFile() as err:
        start = time.perf_counter_ns()
        proc = subprocess.Popen(cmd, stdout=out, stderr=err)
        timer = threading.Timer(timeout, proc.kill)
        timer.start()
        try:
            _, status, usage = os.wait4(proc.pid, 0)
        finally:
            timer.cancel()
        wall = (time.perf_counter_ns() - start) / 1e9
        proc.returncode = os.waitstatus_to_exitcode(status)
        out.seek(0)
        err.seek(0)
        return wall, usage.ru_maxrss, proc.returncode, out.read().decode(), err.read().decode()


HEADER = re.compile(r"persistence intervals in dim (\d+):")
INTERVAL = re.compile(r"\s*\[([^,\[\]]*),([^)\[\]]*)\)\s*$")


def parse_ripser(text):
    """Return (bars per dimension, None) from ripser-format text."""
    bars, dim = {}, None
    for line in text.splitlines():
        if m := HEADER.match(line):
            dim = int(m.group(1))
            bars.setdefault(dim, [])
        elif (m := INTERVAL.match(line)) and dim is not None:
            death = m.group(2).strip()
            bars[dim].append((float(m.group(1)), math.inf if death == "" else float(death)))
    return bars, None


def parse_child(text):
    """Return (bars per dimension, call seconds) from a child's JSON."""
    doc = json.loads(text)
    diagrams = {int(d): [(float(b), float(e)) for b, e in bars] for d, bars in doc["dgms"].items()}
    return diagrams, doc["call_s"]


def close(x, y):
    if not math.isfinite(x) or not math.isfinite(y):
        return x == y == math.inf
    return abs(x - y) <= TOLERANCE * max(1.0, abs(x), abs(y))


def bars_match(a, b):
    return close(a[0], b[0]) and close(a[1], b[1])


def rematch(want, have, owner, start):
    """Reassign pairs along an augmenting path and return the free index it used."""
    pending = deque([start])
    parent = {start: None}
    while pending:
        i = pending.popleft()
        for j, bar in enumerate(have):
            previous = owner[j]
            if previous in parent or not bars_match(want[i], bar):
                continue
            if previous is None:
                free = j
                while i != start:
                    owner[j] = i
                    i, j = parent[i]
                owner[j] = start
                return free
            parent[previous] = i, j
            pending.append(previous)
    return None


def mismatch(ref, got):
    """Empty when the diagrams agree under the rule in the module docstring, else the first difference."""
    for dim in sorted(set(ref) | set(got)):
        want, have = sorted(ref.get(dim, [])), sorted(got.get(dim, []))
        if len(want) != len(have):
            return f"dim {dim}: {len(want)} bars in the reference, {len(have)} here"
        free = list(range(len(have)))
        owner = [None] * len(have)
        for i, bar in enumerate(want):
            for j in free:
                if bars_match(bar, have[j]):
                    owner[j] = i
                    break
            else:
                j = rematch(want, have, owner, i)
                if j is None:
                    b, d = bar
                    return f"dim {dim}: no match for ({b:.6g}, {d:.6g})"
            free.remove(j)
    return ""


def exit_note(code, err):
    tail = err.strip().splitlines()[-1:] or [""]
    return f"exit {code}: {tail[0][:120]}"


def timing_row(walls, calls, rss_kb, checked):
    return {
        "status": "OK" if checked else "UNCHECKED", "note": "",
        "median": statistics.median(walls), "max": max(walls), "rss_mib": rss_kb / 1024,
        "call": statistics.median(calls) if calls else None,
    }


def measure(cmd, parse, ref, is_reference, reps, timeout):
    """One warm-up and `reps` timed runs. Return the row fields and the baseline diagram.

    Without a reference diagram, the first run sets the baseline for the
    later runs of the arm and the status is UNCHECKED.
    """
    walls, calls, rss, base = [], [], 0, ref
    for run in range(reps + 1):
        wall, kb, code, out, err = run_once(cmd, timeout)
        if code != 0:
            return {"status": "ERROR", "note": exit_note(code, err)}, base
        try:
            bars, call_s = parse(out)
        except (AttributeError, KeyError, TypeError, ValueError):
            return {"status": "INVALID", "note": "unrecognized diagram output"}, base
        if not bars.get(0):
            return {"status": "INVALID", "note": "missing H0 bars"}, base
        if base is None:
            base = bars
        if reason := mismatch(base, bars):
            return {"status": "INVALID", "note": reason}, base
        if run:
            walls.append(wall)
            rss = max(rss, kb)
            if call_s is not None:
                calls.append(call_s)
    return timing_row(walls, calls, rss, ref is not None or is_reference), base


def cpu_ranges(cpus):
    out, cpus = [], sorted(cpus)
    while cpus:
        end = 0
        while end + 1 < len(cpus) and cpus[end + 1] == cpus[end] + 1:
            end += 1
        out.append(str(cpus[0]) if end == 0 else f"{cpus[0]}-{cpus[end]}")
        cpus = cpus[end + 1:]
    return ",".join(out)


def provenance(args, bins, probe):
    with open("/proc/cpuinfo") as f:
        model = next((ln.split(":", 1)[1].strip() for ln in f if ln.startswith("model name")), "unknown")
    git = ["git", "-C", str(ROOT)]
    dirty = " (dirty)" if capture(git + ["status", "--porcelain"]) else ""
    lines = [
        f"- date: {datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')}",
        f"- git commit: {capture(git + ['rev-parse', 'HEAD'])}{dirty}",
        f"- CPU: {model}",
        f"- affinity of this process: {cpu_ranges(os.sched_getaffinity(0))}",
        "- thread variables: " + " ".join(f"{v}={os.environ.get(v, 'unset')}" for v in THREAD_VARS),
        f"- holos: `{capture([bins['holos'], '--version'])}`, sha256 `{sha256(bins['holos'])}`",
    ]
    for key in ("ripser", "ripser-coeff"):
        if bins[key]:
            lines.append(f"- {key}: `{os.path.basename(bins[key])}`, sha256 `{sha256(bins[key])}`")
    lines.append("- packages: " + ", ".join(f"{label} {probe.get(k) or 'absent'}" for k, label in PACKAGE_LABELS.items()))
    lines.append(f"- timed runs per arm: {args.reps}, after 1 warm-up run; multi-thread arms use {args.threads} threads")
    return lines


RECORD_NOTE = (
    f"Diagram rule: endpoints match when |x - y| <= {TOLERANCE:g} * max(1, |x|, |y|), and "
    "infinite endpoints must both be infinite. The reference is the holos CLI at one thread. "
    "Time is whole-process wall time. Call is the time of the in-process call alone, for "
    "Python tools. Peak RSS is the largest ru_maxrss from wait4 over the timed runs. "
    "Memory inherited from the parent before exec can mask differences between small runs. "
    "Ratio is the median time divided by the median time of ripser at one thread. "
    "OK means the diagram matched the reference on every run. UNCHECKED means the run "
    "had no reference."
)


def threshold_rule(entry):
    return "enclosing radius" if entry.tau == 1.0 else f"{entry.tau} * enclosing radius"


def corpus_lines(metas):
    lines = []
    for e, m in metas.items():
        edges = "n/a" if m["edges"] is None else m["edges"]
        lines.append(f"| {e.name} | {e.family} | {e.n} | {e.dim} | {e.seed} | {e.max_dim} | {e.modulus} | "
                     f"{threshold_rule(e)} = {m['threshold']!r} | {edges} | `{m['input_sha256'][:16]}` |")
    return lines


def ripser_baseline(rows):
    """Median time of ripser at one thread, by entry."""
    return {r["entry"]: r["median"] for r in rows
            if r["tool"] == "ripser" and r["threads"] == 1 and "median" in r}


def cell(value, spec):
    return "n/a" if value is None else format(value, spec)


def result_line(r, base):
    ratio = r["median"] / base[r["entry"]] if "median" in r and r["entry"] in base else None
    cells = [r["entry"], TOOLS[r["tool"]], r["threads"], r["status"],
             cell(r.get("median"), ".3f"), cell(r.get("max"), ".3f"), cell(r.get("call"), ".3f"),
             cell(r.get("rss_mib"), ".1f"), cell(ratio, ".2f"), r["note"]]
    return "| " + " | ".join(map(str, cells)) + " |"


def write_record(path, args, bins, probe, metas, rows):
    base = ripser_baseline(rows)
    out = ["<!-- Generated by benchmarks/compare.py. Do not edit; rerun the script. -->", "",
           "# Cross-tool comparison", "", *provenance(args, bins, probe), "", RECORD_NOTE, "",
           "## Corpus", "",
           "| entry | family | n | dim | seed | max dim | modulus | threshold | edges | input sha256 |",
           "|:--|:--|--:|--:|--:|--:|--:|:--|--:|:--|",
           *corpus_lines(metas),
           "", "## Results", "",
           "| entry | tool | threads | status | median (s) | max (s) | call median (s) | peak RSS (MiB) | ratio | note |",
           "|:--|:--|--:|:--|--:|--:|--:|--:|--:|:--|",
           *[result_line(r, base) for r in rows],
           "", "## Command lines", "",
           *[f"- `{r['entry']}`, {TOOLS[r['tool']]}, {r['threads']} thread(s): `{r['cmd']}`" for r in rows]]
    Path(path).write_text("\n".join(out) + "\n")


def plan(entries, tools, threads):
    """Yield (entry, tool, thread count) in run order. The holos CLI at one thread comes first."""
    for entry in entries:
        for tool in ["holos", *tools]:
            counts = [1, threads] if tool in ("holos", "gph") and threads > 1 else [1]
            for count in counts:
                yield entry, tool, count


def build_parser(names):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--holos", default=str(ROOT / "target/release/holos"), help="holos CLI binary")
    ap.add_argument("--ripser", default=os.environ.get("RIPSER_BIN"), help="ripser binary (env RIPSER_BIN)")
    ap.add_argument("--ripser-coeff", default=os.environ.get("RIPSER_COEFF_BIN"),
                    help="ripser binary built with coefficients, used for odd moduli (env RIPSER_COEFF_BIN)")
    ap.add_argument("--python", default=sys.executable, help="interpreter for the Python arms")
    ap.add_argument("--tools", default=",".join(t for t in TOOLS if t != "holos"),
                    help="comma list from ripser, holos-py, gph, ripserpy; the holos CLI always runs")
    ap.add_argument("--only", help=f"comma list of corpus entries: {', '.join(names)}")
    ap.add_argument("--reps", type=int, default=5, help="timed runs per arm (default 5)")
    ap.add_argument("--threads", type=int, default=4, help="thread count of the multi-thread arms (default 4)")
    ap.add_argument("--timeout", type=float, default=3600, help="seconds allowed per run (default 3600)")
    ap.add_argument("--out", default=str(HERE / "results_compare.md"), help="markdown record")
    ap.add_argument("--data", default=str(HERE / "data/compare"), help="directory for the generated inputs")
    ap.add_argument("--dry-run", action="store_true", help="print the plan and run nothing")
    return ap


def check_binaries(ap, bins, threads):
    for key, path in bins.items():
        if (path or key == "holos") and not os.access(path or "", os.X_OK):
            ap.error(f"{key} binary is missing or not executable: {path}")
    if threads > len(os.sched_getaffinity(0)):
        print("warning: --threads exceeds the CPUs in this process's affinity", file=sys.stderr)


def selection(args, names):
    """The requested tools and entries, and the names that match neither."""
    tools = [t for t in args.tools.split(",") if t]
    wanted = args.only.split(",") if args.only else names
    unknown = [t for t in tools if t not in TOOLS or t == "holos"]
    unknown += [e for e in wanted if e not in names]
    return tools, wanted, unknown


def parse_args():
    """Parse and check the command line. Replace `tools` with a list and add `entries` and `bins`."""
    names = [e.name for e in CORPUS]
    ap = build_parser(names)
    args = ap.parse_args()
    tools, wanted, unknown = selection(args, names)
    if unknown or args.reps < 1 or args.threads < 1:
        ap.error(f"unknown tool or entry ({', '.join(unknown)}), or --reps or --threads below 1")
    args.tools = tools
    args.entries = [e for e in CORPUS if e.name in wanted]
    args.bins = {"holos": args.holos, "ripser": args.ripser, "ripser-coeff": args.ripser_coeff}
    if not args.dry_run:
        check_binaries(ap, args.bins, args.threads)
    return args


def probe_python(python):
    """Package versions in the interpreter of the Python arms, or {} when the probe fails."""
    probed = capture([python, "-c", PROBE])
    return json.loads(probed) if probed.startswith("{") else {}


def dry_run_metas(entries, data):
    """Placeholder metadata: the paths a real run would write and no threshold."""
    metas = {}
    for entry in entries:
        suffix = "sparse" if entry.fmt == "sparse" else "lower"
        metas[entry] = {"threshold": "<threshold>", "input": str(data / f"{entry.name}.{suffix}"),
                        "cloud": str(data / f"{entry.name}.csv")}
    return metas


def arm_command(tool, entry, meta, count, args):
    bins = {k: v or k for k, v in args.bins.items()}
    return command(tool, entry, meta, count, bins, args.python)


def dry_run(args, metas):
    shown = None
    for entry, tool, count in plan(args.entries, args.tools, args.threads):
        if entry != shown:
            print(f"{entry.name}: {entry.family}, n={entry.n}, dim={entry.dim}, seed={entry.seed}, "
                  f"max dim {entry.max_dim}, modulus {entry.modulus}, "
                  f"threshold {threshold_rule(entry)}, {entry.fmt}")
            shown = entry
        reason = skip_reason(tool, entry, args.bins, None)
        note = f" (skipped: {reason})" if reason else ""
        cmd = show(arm_command(tool, entry, metas[entry], count, args))
        print(f"  {TOOLS[tool]}, {count} thread(s){note}: {cmd}")
    arms = len(list(plan(args.entries, args.tools, args.threads)))
    print(f"\n{arms} arms, each with 1 warm-up and {args.reps} timed runs. "
          "Python arms run only when importable. Nothing was run.")
    return 0


def run_arm(cmd, tool, count, entry, reference, args):
    """Measure one arm. An OK holos CLI run at one thread stores its diagram in `reference`."""
    parse = parse_ripser if tool in ("holos", "ripser") else parse_child
    is_reference = tool == "holos" and count == 1
    result, bars = measure(cmd, parse, reference.get(entry), is_reference, args.reps, args.timeout)
    if is_reference and result["status"] == "OK":
        reference[entry] = bars
    return result


def run_all(args, metas, probe):
    rows, reference = [], {}
    for entry, tool, count in plan(args.entries, args.tools, args.threads):
        cmd = arm_command(tool, entry, metas[entry], count, args)
        row = {"entry": entry.name, "tool": tool, "threads": count, "cmd": show(cmd)}
        if reason := skip_reason(tool, entry, args.bins, probe):
            row |= {"status": "SKIPPED", "note": reason}
        else:
            row |= run_arm(cmd, tool, count, entry, reference, args)
        rows.append(row)
        print(f"{entry.name} {TOOLS[tool]} x{count}: {row['status']} {row['note']}", file=sys.stderr)
        write_record(args.out, args, args.bins, probe, metas, rows)
    print(f"record written to {args.out}", file=sys.stderr)
    return 1 if any(r["status"] in ("INVALID", "ERROR") for r in rows) else 0


def main():
    if len(sys.argv) > 2 and sys.argv[1] == "--child":
        return child(json.loads(sys.argv[2]))
    args = parse_args()
    data = Path(args.data)
    if args.dry_run:
        return dry_run(args, dry_run_metas(args.entries, data))
    probe = probe_python(args.python)
    metas = {entry: prepare(entry, data) for entry in args.entries}
    return run_all(args, metas, probe)


if __name__ == "__main__":
    sys.exit(main())
