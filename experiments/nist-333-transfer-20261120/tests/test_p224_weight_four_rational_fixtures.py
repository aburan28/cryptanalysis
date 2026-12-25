import importlib.util
import json
import sys
import unittest
from pathlib import Path


ROOT = Path(__file__).parents[1]
SPEC = importlib.util.spec_from_file_location(
    "p224_weight_four_rational_fixtures_tested",
    ROOT / "src" / "p224_weight_four_rational_fixtures.py",
)
fixtures = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules[SPEC.name] = fixtures
SPEC.loader.exec_module(fixtures)


class P224WeightFourRationalFixtureTests(unittest.TestCase):
    @classmethod
    def paths(cls):
        return (
            ROOT / "artifacts" / "p224_additive_source_fixtures.json",
            ROOT / "artifacts" / "p224_interpolation_source_fixtures.json",
            ROOT
            / "artifacts"
            / "p224_interpolation_destination_orientation.json",
            ROOT / "artifacts" / "p224_weight_three_interpolation.json",
            ROOT
            / "artifacts"
            / "p224_weight_four_polynomial_interpolation.json",
            ROOT / "WEIGHT_FOUR_RATIONAL_PROTOCOL.md",
        )

    @classmethod
    def setUpClass(cls):
        cls.expected = json.loads(
            (
                ROOT
                / "artifacts"
                / "p224_weight_four_rational_source_fixtures.json"
            ).read_text()
        )
        cls.actual = fixtures.build_certificate(*cls.paths())

    def test_committed_certificate_is_current(self):
        self.assertEqual(self.actual, self.expected)

    def test_shared_denominator_parameter_count_and_split(self):
        result = self.actual
        self.assertEqual(result["model"]["homogeneous_coefficient_count"], 91)
        self.assertEqual(result["model"]["projective_degrees_of_freedom"], 90)
        self.assertEqual(len(result["training_names"]), 15)
        self.assertEqual(len(result["heldout_names"]), 4)
        self.assertTrue(
            set(result["excluded_exposed_heldout_names"]).isdisjoint(
                result["training_names"] + result["heldout_names"]
            )
        )


if __name__ == "__main__":
    unittest.main()
