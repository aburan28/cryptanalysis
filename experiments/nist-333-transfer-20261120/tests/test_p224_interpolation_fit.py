import importlib.util
import json
import sys
import unittest
from pathlib import Path


ROOT = Path(__file__).parents[1]
SPEC = importlib.util.spec_from_file_location(
    "p224_interpolation_fit_tested", ROOT / "src" / "p224_interpolation_fit.py"
)
fit = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules[SPEC.name] = fit
SPEC.loader.exec_module(fit)


class P224InterpolationFitTests(unittest.TestCase):
    def setUp(self):
        self.field = fit.roots.additive.ft.nist.FFContext(101, (0, 1))

    def test_unique_projective_kernel(self):
        field = self.field
        rows = [
            [field.one, field.zero, -field.one],
            [field.zero, field.one, -field.one],
        ]
        rank, free_column, vector = fit.unique_projective_kernel(rows, 3, field)
        self.assertEqual(rank, 2)
        self.assertEqual(free_column, 2)
        self.assertEqual(vector, [field.one, field.one, field.one])

    def test_rank_deficiency_rejects_nonunique_model(self):
        field = self.field
        rows = [[field.one, field.zero, field.zero]]
        with self.assertRaisesRegex(ValueError, "nullity 2"):
            fit.unique_projective_kernel(rows, 3, field)

    def test_committed_rejection_is_current(self):
        expected = json.loads(
            (ROOT / "artifacts" / "p224_weight_three_interpolation.json").read_text()
        )
        actual = fit.build_certificate(
            ROOT / "artifacts" / "p224_additive_source_fixtures.json",
            ROOT / "artifacts" / "p224_interpolation_source_fixtures.json",
            ROOT / "artifacts" / "p224_interpolation_tian_systems.json",
            ROOT
            / "artifacts"
            / "p224_interpolation_destination_orientation.json",
            ROOT / "artifacts",
        )
        self.assertEqual(actual, expected)
        self.assertFalse(actual["frozen_weight_three_rung_accepted"])
        self.assertTrue(actual["frozen_weight_three_rung_rejected"])
        self.assertEqual(actual["rejection"]["failure_count"], 24)
        self.assertTrue(actual["checks"]["all_training_coordinates_reproduced_exactly"])
        self.assertFalse(
            actual["checks"]["all_four_heldout_divisors_reproduced_exactly"]
        )


if __name__ == "__main__":
    unittest.main()
