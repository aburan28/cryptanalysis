import importlib.util
import json
import sys
import unittest
from pathlib import Path


ROOT = Path(__file__).parents[1]
SPEC = importlib.util.spec_from_file_location(
    "p224_interpolation_fixtures", ROOT / "src" / "p224_interpolation_fixtures.py"
)
fixtures = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules["p224_interpolation_fixtures"] = fixtures
SPEC.loader.exec_module(fixtures)


class P224InterpolationFixtureTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.result = fixtures.build_certificate(
            ROOT / "artifacts" / "p224_additive_source_fixtures.json",
            ROOT / "artifacts" / "p224_interpolation_status.json",
        )

    def test_frozen_training_and_heldout_split(self):
        self.assertEqual(len(self.result["training_names"]), 13)
        self.assertEqual(len(self.result["new_training_names"]), 9)
        self.assertEqual(len(self.result["heldout_names"]), 4)
        self.assertTrue(
            set(self.result["training_names"]).isdisjoint(self.result["heldout_names"])
        )

    def test_source_rank_and_independent_third_direction(self):
        self.assertEqual(self.result["weight_three_feature_count"], 7)
        self.assertEqual(self.result["training_evaluation_rank"], 7)
        self.assertNotEqual(
            self.result["source_basis"]["integer_determinant"], 0
        )
        self.assertTrue(all(self.result["checks"].values()))

    def test_orientation_graph_covers_every_new_fixture(self):
        selected = {
            name
            for row in self.result["orientation_relations"]
            for name in row["selects"]
        }
        self.assertEqual(selected, set(fixtures.NEW_TRAINING) | set(fixtures.NEW_HELDOUT))
        self.assertEqual(len(self.result["orientation_relations"]), 12)

    def test_scope_keeps_destination_obligations_open(self):
        self.assertFalse(self.result["signed_destination_fixtures_acquired"])
        self.assertFalse(self.result["weight_three_interpolation_verified"])
        self.assertFalse(self.result["global_interpolation_verified"])

    def test_committed_artifact_is_current(self):
        artifact = json.loads(
            (ROOT / "artifacts" / "p224_interpolation_source_fixtures.json").read_text()
        )
        self.assertEqual(self.result, artifact)


if __name__ == "__main__":
    unittest.main()
