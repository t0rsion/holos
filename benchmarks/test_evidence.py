"""Check the evidence gates in the bipersistence runners."""

import subprocess
import tempfile
import unittest
from argparse import Namespace
from pathlib import Path
from unittest.mock import patch

import persistent_demo
from external_bipersistence_record import combine_record, report_ranks
from v09_bipersistence.data import TWO_CYCLES
from v09_bipersistence.evidence import (
    reject_corruption,
    validate_evidence,
    validate_source,
)

DIGEST_ERROR = "holos proof: bipersistence artifact digest differs from its content\n"


class CorruptionTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.directory = Path(directory.name)
        self.checker = Path("holos-check")
        self.artifact = self.directory / "original.holosbp"
        self.artifact.write_bytes(b"HOLOSBP\0\x02" + bytes(32))

    @patch("subprocess.run")
    def test_checker_rejects_the_modified_payload(self, run):
        run.return_value = subprocess.CompletedProcess([], 1, "", DIGEST_ERROR)
        rejected = reject_corruption(self.checker, self.artifact, self.directory)
        self.assertTrue(rejected)
        corrupted = Path(run.call_args.args[0][1])
        self.assertEqual(corrupted.read_bytes(), b"HOLOSBP\0\x03" + bytes(32))
        self.assertEqual(self.artifact.read_bytes(), b"HOLOSBP\0\x02" + bytes(32))

    @patch("subprocess.run")
    def test_only_the_expected_digest_failure_counts(self, run):
        for status, stderr in (
            (0, DIGEST_ERROR),
            (-11, DIGEST_ERROR),
            (101, DIGEST_ERROR),
            (1, ""),
            (1, 'read "corrupted.holosbp": No such file or directory\n'),
            (1, "holos proof: circular artifact digest differs from its content\n"),
            (1, DIGEST_ERROR + "unexpected error\n"),
        ):
            run.return_value = subprocess.CompletedProcess([], status, "", stderr)
            with self.subTest(status=status, stderr=stderr), self.assertRaises(RuntimeError):
                reject_corruption(self.checker, self.artifact, self.directory)

    @patch("subprocess.run")
    def test_resealed_class_must_fail_at_the_expected_replay_check(self, run):
        artifact = self.directory / "class.hspc"
        original = b"HOLOSPC" + bytes(40)
        changed = original[:-1] + b"1"
        artifact.write_bytes(original)
        expected = "holos proof: persistent-class interval is absent from replay"

        def check(stdout, stderr):
            run.return_value = subprocess.CompletedProcess([], 1, stdout, stderr)
            return persistent_demo.rejected_mutation_record(
                self.checker, artifact, self.directory, "wrong_birth", original,
                changed, {}, True, "semantic", ".hspc",
            )

        self.assertEqual(check("", expected)["checker_response"], expected)
        for output, message in (("stale output", expected), ("", DIGEST_ERROR), ("", "read error")):
            with self.subTest(message=message), self.assertRaises(RuntimeError):
                check(output, message)


class SourceTests(unittest.TestCase):
    @patch("subprocess.run")
    def test_checked_source_matches_labels_weights_and_isolates(self, run):
        edges = ((1, 2, 1.0), (0, 1, 0.25))
        checker = Path("holos-check")
        artifact = Path("case.holosbp")
        source = "# vertex-count 4\n0 1 0.25\n1 2 1\n"
        run.return_value = subprocess.CompletedProcess([], 0, source, "")
        validate_source(checker, artifact, 4, edges)
        self.assertEqual(
            run.call_args.args[0], ["holos-check", "case.holosbp", "--emit", "source"]
        )
        for status, output in (
            (1, source),
            (0, source.replace("count 4", "count 3")),
            (0, source.replace("0 1", "0 2")),
            (0, source.replace("0.25", "0.25000000000000006")),
            (0, source + "1 2 1\n"),
            (0, source + "incomplete\n"),
        ):
            run.return_value = subprocess.CompletedProcess([], status, output, "")
            with self.subTest(status=status, output=output), self.assertRaises(RuntimeError):
                validate_source(checker, artifact, 4, edges)


class EvidenceValidationTests(unittest.TestCase):
    def setUp(self):
        self.case = TWO_CYCLES
        self.producer = {
            "nodes": self.case.expected_nodes,
            "covers": self.case.expected_cover_maps,
            "rectangles": len(self.case.rectangles),
            "regions": len(self.case.regions),
            "atlases": int(self.case.class_selection is not None),
            "circular": int(self.case.circular),
        }
        self.checker = {
            "modulus": 47,
            "vertices": self.case.vertex_count,
            "edges": len(self.case.edges),
            "scales": len(self.case.scales),
            "densities": len(self.case.minimum_degrees),
            "covers": self.case.expected_cover_maps,
            "rectangles": len(self.case.rectangles),
            "regions": len(self.case.regions),
            "atlases": int(self.case.class_selection is not None),
            "circular": int(self.case.circular),
        }
        self.report = {
            "format": "holos-degree-rips-report-v1",
            "modulus": 47,
            "scales": list(self.case.scales),
            "minimum_degrees": list(self.case.minimum_degrees),
            "nodes": [
                {"scale_index": scale, "density_index": density}
                for scale in range(len(self.case.scales))
                for density in range(len(self.case.minimum_degrees))
            ],
            "rectangles": [{}] * len(self.case.rectangles),
            "regions": [
                {"grades": [list(grade) for grade in region]}
                for region in self.case.regions
            ],
            "class_atlases": [{}] * int(self.case.class_selection is not None),
            "circular_families": [{}] * int(self.case.circular),
        }

    def test_frozen_case_evidence_is_accepted(self):
        validate_evidence(self.case, self.producer, self.checker, self.report)

    def test_report_rejects_wrong_modulus(self):
        report = {**self.report, "modulus": 2}
        with self.assertRaisesRegex(RuntimeError, "report modulus"):
            validate_evidence(self.case, self.producer, self.checker, report)

    def test_report_rejects_changed_axes_and_repeated_grades(self):
        nodes = self.report["nodes"]
        for field, value in (
            ("scales", [1, 2, 4]),
            ("minimum_degrees", [7, 5, 4, 3, 2, 1, 0]),
            ("nodes", [nodes[1], *nodes[1:]]),
        ):
            report = {**self.report, field: value}
            with self.subTest(field=field), self.assertRaisesRegex(RuntimeError, "grid"):
                validate_evidence(self.case, self.producer, self.checker, report)

    def test_checker_rejects_wrong_modulus_vertex_count_and_edge_count(self):
        for field, value in (("modulus", 2), ("vertices", 1), ("edges", 1)):
            checker = {**self.checker, field: value}
            with self.subTest(field=field), self.assertRaises(RuntimeError):
                validate_evidence(self.case, self.producer, checker, self.report)


class ExternalRecordTests(unittest.TestCase):
    def _record(self, external_cases):
        root = Path(__file__).resolve().parents[1]
        options = Namespace(
            input=root / "benchmarks/cases.json",
            holos=root / "target/release/holos",
        )
        external = {"status": "pass", "cases": external_cases}
        provenance = {"root": str(root), "external_python": "python"}
        holos_cases = [{"name": "case-a", "ranks": [1]}]
        return combine_record(options, holos_cases, external, provenance)

    def test_only_a_complete_comparison_passes(self):
        expected = {
            "name": "case-a",
            "multipers_hilbert_ranks": [1],
            "gudhi_slice_ranks": [1],
        }
        extra = {**expected, "name": "case-b"}
        self.assertEqual(self._record([expected])["status"], "pass")
        self.assertEqual(self._record([])["status"], "unavailable")
        for cases in ([expected, expected], [expected, extra]):
            with self.subTest(cases=cases):
                self.assertEqual(self._record(cases)["status"], "mismatch")

    def test_report_rejects_duplicate_grid_coordinates(self):
        case = {"name": "case-a", "scales": [1.0], "minimum_degrees": [0]}
        node = {"scale_index": 0, "density_index": 0, "rank": 1}
        with self.assertRaisesRegex(ValueError, "duplicate node"):
            report_ranks({"nodes": [node, node]}, case)
