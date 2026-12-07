import importlib.util
import json
import sys
import unittest
from pathlib import Path


ROOT = Path(__file__).parents[1]
SPEC = importlib.util.spec_from_file_location(
    "p224_interpolation_status", ROOT / "src" / "p224_interpolation_status.py"
)
status = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules["p224_interpolation_status"] = status
SPEC.loader.exec_module(status)


class P224InterpolationStatusTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.result = status.build_status(
            ROOT / "artifacts" / "p224_additive_source_fixtures.json",
            ROOT / "artifacts" / "p224_symmetric_ladder.json",
        )

    def test_weighted_basis_counts(self):
        counts = {
            row["maximum_weight"]: row["feature_count"]
            for row in self.result["degree_audits"]
        }
        self.assertEqual(counts, {2: 4, 3: 7, 4: 13, 6: 35})

    def test_four_samples_do_not_identify_global_map(self):
        self.assertEqual(self.result["selected_sample_count"], 4)
        self.assertFalse(self.result["global_interpolation_verified"])
        degree_three = next(
            row
            for row in self.result["degree_audits"]
            if row["maximum_weight"] == 3
        )
        self.assertEqual(degree_three["evaluation_rank"], 4)
        self.assertFalse(degree_three["all_coordinates_rationally_identified"])
        self.assertTrue(
            all(
                row["rational_coefficient_nullity"] > 1
                for row in degree_three["coordinates"]
            )
        )

    def test_next_rung_is_preregistered(self):
        rung = self.result["next_falsification_rung"]
        self.assertEqual(rung["required_generic_training_samples"], 13)
        self.assertEqual(rung["additional_training_samples_needed"], 9)
        self.assertEqual(rung["required_independent_heldout_samples"], 4)
        self.assertEqual(rung["total_oriented_fixture_target"], 17)

    def test_committed_artifact_is_current(self):
        artifact = json.loads(
            (ROOT / "artifacts" / "p224_interpolation_status.json").read_text()
        )
        self.assertEqual(self.result, artifact)


if __name__ == "__main__":
    unittest.main()
