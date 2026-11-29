from __future__ import annotations

import importlib.util
import sys
import unittest
from pathlib import Path


ROOT = Path(__file__).parents[1]
SPEC = importlib.util.spec_from_file_location(
    "marking_descent_receipt", ROOT / "src" / "marking_descent_receipt.py"
)
receipt = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules["marking_descent_receipt"] = receipt
SPEC.loader.exec_module(receipt)


class MarkingDescentReceiptTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.control = receipt.build_p256_control()

    def test_retained_p256_control_replays_full_marking_descent(self):
        self.assertEqual(self.control["format"], receipt.VERIFICATION_FORMAT)
        self.assertEqual(self.control["line_count"], 28)
        self.assertEqual(self.control["source_bitangent_checks"], 28)
        self.assertEqual(self.control["descended_bitangent_checks"], 28)
        self.assertEqual(self.control["coordinate_round_trip_checks"], 28)
        self.assertTrue(self.control["labels_recomputed_from_syzygetic_fingerprints"])
        self.assertTrue(self.control["descended_lines_closed_under_frobenius"])
        self.assertEqual(sum(self.control["frobenius_orbit_lengths"]), 28)
        audit = self.control["aronhold_completion_audit"]
        self.assertEqual(audit["fixed_anchor_count"], 4)
        self.assertEqual(audit["candidate_fifth_anchor_count"], 6)
        self.assertEqual(audit["completion_count"], 2)
        self.assertEqual(len(audit["completion_characteristics"]), 2)
        self.assertTrue(audit["supplied_completion_is_enumerated"])
        self.assertTrue(self.control["mutation_controls"]["changed_coordinate_matrix_rejected"])

    def test_p224_cli_requires_hash_bound_full_receipt(self):
        source = (ROOT / "src" / "marking_descent_receipt.py").read_text()
        self.assertIn("receipt is not bound to the retained quartics", source)
        self.assertIn("receipt must contain 28 distinct labelled projective lines", source)
        self.assertIn("the retained rational bitangent X=0 is absent", source)


if __name__ == "__main__":
    unittest.main()
