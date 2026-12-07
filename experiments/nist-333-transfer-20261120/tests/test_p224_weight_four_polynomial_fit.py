import importlib.util
import json
import sys
import unittest
from pathlib import Path


ROOT = Path(__file__).parents[1]
SPEC = importlib.util.spec_from_file_location(
    "p224_weight_four_polynomial_fit_tested",
    ROOT / "src" / "p224_weight_four_polynomial_fit.py",
)
polynomial = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules[SPEC.name] = polynomial
SPEC.loader.exec_module(polynomial)


class P224WeightFourPolynomialFitTests(unittest.TestCase):
    def test_committed_rejection_is_current(self):
        expected = json.loads(
            (
                ROOT
                / "artifacts"
                / "p224_weight_four_polynomial_interpolation.json"
            ).read_text()
        )
        actual = polynomial.build_certificate(
            ROOT / "artifacts" / "p224_additive_source_fixtures.json",
            ROOT / "artifacts" / "p224_interpolation_source_fixtures.json",
            ROOT / "artifacts" / "p224_interpolation_tian_systems.json",
            ROOT
            / "artifacts"
            / "p224_interpolation_destination_orientation.json",
            ROOT / "artifacts",
            ROOT / "WEIGHT_FOUR_INTERPOLATION_PROTOCOL.md",
        )
        self.assertEqual(actual, expected)
        self.assertEqual(actual["training_evaluation_rank"], 13)
        self.assertFalse(actual["frozen_weight_four_polynomial_rung_accepted"])
        self.assertTrue(actual["frozen_weight_four_polynomial_rung_rejected"])
        self.assertEqual(actual["rejection"]["failure_count"], 24)
        self.assertFalse(
            actual["checks"]["all_four_heldout_divisors_reproduced_exactly"]
        )


if __name__ == "__main__":
    unittest.main()
