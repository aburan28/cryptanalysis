import importlib.util
import json
import sys
import unittest
from pathlib import Path


ROOT = Path(__file__).parents[1]
SPEC = importlib.util.spec_from_file_location(
    "p224_weight_four_rational_fit_tested",
    ROOT / "src" / "p224_weight_four_rational_fit.py",
)
fit = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules[SPEC.name] = fit
SPEC.loader.exec_module(fit)


class P224WeightFourRationalFitTests(unittest.TestCase):
    def test_committed_rejection_is_current(self):
        expected = json.loads(
            (
                ROOT
                / "artifacts"
                / "p224_weight_four_rational_interpolation.json"
            ).read_text()
        )
        actual = fit.build_certificate(
            ROOT / "artifacts" / "p224_additive_source_fixtures.json",
            ROOT / "artifacts" / "p224_interpolation_source_fixtures.json",
            ROOT / "artifacts" / "p224_interpolation_tian_systems.json",
            ROOT
            / "artifacts"
            / "p224_interpolation_destination_orientation.json",
            ROOT
            / "artifacts"
            / "p224_weight_four_rational_source_fixtures.json",
            ROOT / "artifacts" / "p224_weight_four_rational_tian_systems.json",
            ROOT
            / "artifacts"
            / "p224_weight_four_rational_root_acquisition.json",
            ROOT
            / "artifacts"
            / "p224_weight_four_rational_destination_orientation.json",
            ROOT / "artifacts",
            ROOT / "WEIGHT_FOUR_RATIONAL_PROTOCOL.md",
        )
        self.assertEqual(actual, expected)
        self.assertEqual(actual["constraint_rank"], 90)
        self.assertEqual(actual["constraint_nullity"], 1)
        self.assertTrue(actual["checks"]["all_training_denominators_nonzero"])
        self.assertTrue(
            actual["checks"]["all_training_coordinates_reproduced_exactly"]
        )
        self.assertTrue(
            actual["checks"]["all_fresh_heldout_denominators_nonzero"]
        )
        self.assertFalse(
            actual["checks"][
                "all_four_fresh_heldout_divisors_reproduced_exactly"
            ]
        )
        self.assertFalse(actual["frozen_weight_four_rational_rung_accepted"])
        self.assertTrue(actual["frozen_weight_four_rational_rung_rejected"])
        self.assertEqual(actual["rejection"]["failure_count"], 24)


if __name__ == "__main__":
    unittest.main()
