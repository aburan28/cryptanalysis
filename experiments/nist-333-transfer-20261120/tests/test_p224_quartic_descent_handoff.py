import subprocess
import sys
import unittest
from pathlib import Path


ROOT = Path(__file__).parents[1]


class P224QuarticDescentHandoffTests(unittest.TestCase):
    def test_matrices_and_retained_marking_are_exported(self):
        subprocess.run(
            [sys.executable, str(ROOT / "src" / "export_quartic_descent.py")],
            check=True,
            capture_output=True,
            text=True,
        )
        handoff = (ROOT / "handoff" / "p224_quartic_descent.m").read_text()
        for marker in (
            "FROBENIUS_ISOMORPHISM_M_ENTRIES",
            "HILBERT_90_B_ENTRIES",
            "HILBERT_90_A_ENTRIES",
            "aronholdLines :=",
            "assert #aronholdLines eq 7",
            "descendedAronholdLines :=",
            "DESCENDED_ARONHOLD_LINES",
            "ARONHOLD_COORDINATE_ROUND_TRIP",
        ):
            self.assertIn(marker, handoff)
        self.assertNotIn("MARKING_INPUT_UNAVAILABLE", handoff)
        self.assertNotIn("DESCENDED_ARONHOLD_LINES_UNAVAILABLE", handoff)


if __name__ == "__main__":
    unittest.main()
