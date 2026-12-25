from __future__ import annotations

import importlib.util
import json
import sys
import unittest
from pathlib import Path


ROOT = Path(__file__).parents[1]
SPEC = importlib.util.spec_from_file_location(
    "p224_marking_recovery", ROOT / "src" / "p224_marking_recovery.py"
)
recovery = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules["p224_marking_recovery"] = recovery
SPEC.loader.exec_module(recovery)


class P224MarkingRecoveryTests(unittest.TestCase):
    def test_projective_frame_recovers_known_matrix(self):
        field = recovery.receipt.ft.nist.FFContext(101, [0, 1])
        matrix = [
            [field.e(1), field.e(2), field.e(3)],
            [field.e(0), field.e(1), field.e(4)],
            [field.e(5), field.e(6), field.e(0)],
        ]
        fourth = [
            sum((matrix[row][column] for row in range(3)), field.zero)
            for column in range(3)
        ]
        recovered = recovery.matrix_from_frame(*matrix, fourth, field)
        self.assertEqual(recovered, matrix)

    def test_retained_theta_has_seven_checked_anchors(self):
        theta = json.loads(
            (ROOT / "artifacts" / "p224_finite_field_theta.json").read_text()
        )
        self.assertEqual(theta["curve"], "P-224")
        self.assertEqual(len(theta["aronhold_lines"]), 7)
        self.assertEqual(theta["aronhold_bitangent_checks"], [True] * 7)

    def test_recovery_declares_narrow_scope(self):
        source = (ROOT / "src" / "p224_marking_recovery.py").read_text()
        self.assertIn("no signed divisor, Jacobian map, dual, DLP, or speedup", source)
        self.assertIn("expected one exact P-224 coordinate change", source)


if __name__ == "__main__":
    unittest.main()
