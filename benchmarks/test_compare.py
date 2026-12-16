"""Check diagram comparison and input generation without running a timing study."""

import json
import math
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import compare


class ComparisonTests(unittest.TestCase):
    def test_essential_death_does_not_match_a_finite_endpoint(self):
        finite = {1: [(0.25, 1.0)]}
        essential = {1: [(0.25, math.inf)]}
        self.assertTrue(compare.mismatch(finite, essential))
        self.assertTrue(compare.mismatch(essential, finite))
        self.assertFalse(compare.mismatch(essential, essential))
        self.assertFalse(compare.mismatch(finite, {1: [(0.250001, 1.000001)]}))
        self.assertFalse(compare.close(math.nan, math.nan))
        self.assertFalse(compare.close(-math.inf, math.inf))

    def test_nearby_bars_can_require_a_different_pairing(self):
        a, b = (0.1, 0.5), (0.100009, 0.500009)
        c, d = (0.100001, 0.500001), (0.100002, 0.499992)
        # Only a matches d. A greedy pass pairs a with c, leaving b unmatched.
        self.assertFalse(compare.mismatch({1: [a, b]}, {1: [c, d]}))
        self.assertTrue(compare.mismatch({1: [a, b, b]}, {1: [c, d, d]}))

    def test_reassigning_a_long_chain_of_matches(self):
        # The last bar in got matches only the first reference bar.
        want = [(0.1, 0.5 + 0.000014 * i) for i in range(1025)]
        got = [(0.1, death + 0.000007) for _, death in want[:-1]]
        got.append((0.100001, 0.499995))
        self.assertFalse(compare.mismatch({1: want}, {1: got}))

    def test_nonempty_corpus_requires_an_h0_bar(self):
        for parse, text in (
            (compare.parse_ripser, ""),
            (compare.parse_ripser, "unrecognized output"),
            (compare.parse_ripser, "persistence intervals in dim 0:\n"),
            (compare.parse_ripser, "persistence intervals in dim 1:\n [1,2)\n"),
            (compare.parse_ripser, "persistence intervals in dim 0:\n [bad, )\n"),
            (compare.parse_child, "unrecognized output"),
            (compare.parse_child, '{"dgms": {"0": []}, "call_s": 1}'),
            (compare.parse_child, '{"dgms": {"0": [[0, 1, 2]]}, "call_s": 1}'),
        ):
            result = (1, 1, 0, text, "")
            with self.subTest(text=text), patch.object(compare, "run_once", return_value=result):
                row, base = compare.measure([], parse, None, True, 1, 1)
                self.assertEqual(row["status"], "INVALID")
                self.assertIsNone(base)

    def test_empty_reference_cannot_be_replaced_by_a_later_run(self):
        text = "persistence intervals in dim 0:\n [0, )\n"
        with patch.object(compare, "run_once", return_value=(1, 1, 0, text, "")):
            row, base = compare.measure([], compare.parse_ripser, {}, False, 1, 1)
        self.assertEqual(row["status"], "INVALID")
        self.assertEqual(base, {})

    def test_cli_reference_accepts_a_matching_python_diagram(self):
        text = "persistence intervals in dim 0:\n [0, )\npersistence intervals in dim 1:\n"
        with patch.object(compare, "run_once", return_value=(1, 1, 0, text, "")):
            row, base = compare.measure([], compare.parse_ripser, None, True, 1, 1)
        self.assertEqual(row["status"], "OK")
        text = json.dumps({"dgms": {"0": [[0, math.inf]]}, "call_s": 0.5})
        with patch.object(compare, "run_once", return_value=(1, 1, 0, text, "")):
            row, _ = compare.measure([], compare.parse_child, base, False, 1, 1)
        self.assertEqual(row["status"], "OK")
        self.assertEqual(row["call"], 0.5)

    def test_peak_rss_in_mib_excludes_the_warmup(self):
        text = "persistence intervals in dim 0:\n [0, )\n"
        runs = [(1, kib, 0, text, "") for kib in (4096, 1536, 1024)]
        with patch.object(compare, "run_once", side_effect=runs):
            row, _ = compare.measure([], compare.parse_ripser, None, True, 2, 1)
        row.update(entry="tiny", tool="holos", threads=1)
        self.assertIn(" | 1.5 | ", compare.result_line(row, {}))

    def test_prepare_restores_files_and_paths(self):
        entry = compare.Entry("tiny", "cube", 4, 2, 17, 1, 2, 1.0)
        with tempfile.TemporaryDirectory() as directory:
            data = Path(directory)
            original = compare.prepare(entry, data)
            for key in ("cloud", "input"):
                path = Path(original[key])
                path.write_text("modified")
                self.assertEqual(compare.prepare(entry, data), original)
                self.assertNotEqual(path.read_text(), "modified")
                path.unlink()
                self.assertEqual(compare.prepare(entry, data), original)
                self.assertTrue(path.is_file())
            stale = dict(original, input="elsewhere.lower")
            (data / "tiny.json").write_text(json.dumps(stale))
            self.assertEqual(compare.prepare(entry, data), original)

    def test_prepare_replaces_stale_metadata_for_unchanged_inputs(self):
        entry = compare.Entry("tiny", "lattice", 4, 2, 17, 1, 2, 0.75)
        with tempfile.TemporaryDirectory() as directory:
            data = Path(directory)
            path = data / "tiny.json"
            for case in (entry, entry._replace(fmt="sparse")):
                original = compare.prepare(case, data)
                for stale in (dict(original, threshold=0.5),
                              dict(original, radius=2.0, threshold=2.0 * case.tau),
                              dict(original, edges=0)):
                    with self.subTest(fmt=case.fmt, stale=stale):
                        path.write_text(json.dumps(stale))
                        self.assertEqual(compare.prepare(case, data), original)
                        self.assertEqual(json.loads(path.read_text()), original)
