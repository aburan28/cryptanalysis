import importlib.util
import json
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).parents[1]
SPEC = importlib.util.spec_from_file_location(
    "p224_symmetric_ladder", ROOT / "src" / "p224_symmetric_ladder.py"
)
ladder = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules["p224_symmetric_ladder"] = ladder
SPEC.loader.exec_module(ladder)


class P224SymmetricLadderTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.result = ladder.build_certificate(
            ROOT / "artifacts" / "p224_destination_weil_bridge.json",
            ROOT / "artifacts" / "p224_additive_source_fixtures.json",
            ROOT / "artifacts" / "p224_additive_tian_systems.json",
            ROOT / "artifacts",
            ROOT / "artifacts" / "p224_additive_ladder.json",
        )

    def test_all_invariant_samples_replay(self):
        self.assertEqual(self.result["sample_count"], 8)
        self.assertEqual(self.result["selected_sample_count"], 4)
        self.assertTrue(all(self.result["checks"].values()))
        self.assertTrue(self.result["permutation_invariant_samples_ready"])

    def test_committed_artifact_is_current(self):
        artifact = json.loads(
            (ROOT / "artifacts" / "p224_symmetric_ladder.json").read_text()
        )
        self.assertEqual(self.result, artifact)

    def test_orientation_and_exceptional_boundary_are_explicit(self):
        self.assertFalse(self.result["global_interpolation_verified"])
        self.assertFalse(self.result["exceptional_charts_verified"])
        self.assertEqual(
            self.result["current_chart"]["regular_when"],
            "disc(U)*v2*good_pivot != 0",
        )
        for fixture in self.result["fixtures"]:
            self.assertEqual(
                {row["orientation"] for row in fixture["candidates"]},
                {"selected", "inverse"},
            )

    def test_symmetric_coordinates_roundtrip(self):
        _, target, _, _, _, _ = ladder.bridge.load_p224()
        field = target.field
        artifact = json.loads(
            (ROOT / "artifacts" / "p224_additive_root_p.json").read_text()
        )
        encoded = artifact["divisor_orbits"][0]["representative_divisor"]
        divisor = ladder.decode_divisor(encoded, field)
        coordinates = ladder.symmetric_coordinates(divisor, field)
        self.assertEqual(ladder.divisor_from_symmetric(coordinates, field), divisor)

    def test_monic_cubic_is_required(self):
        _, target, _, _, _, _ = ladder.bridge.load_p224()
        field = target.field
        malformed = ladder.bridge.Divisor(
            (field.one, field.one), (field.zero,)
        )
        with self.assertRaisesRegex(ValueError, "monic cubic"):
            ladder.symmetric_coordinates(malformed, field)


if __name__ == "__main__":
    unittest.main()
