import importlib.util
import json
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).parents[1]
SPEC = importlib.util.spec_from_file_location(
    "p224_additive_ladder", ROOT / "src" / "p224_additive_ladder.py"
)
ladder = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules["p224_additive_ladder"] = ladder
SPEC.loader.exec_module(ladder)


class P224AdditiveLadderTests(unittest.TestCase):
    def test_coordinate_fixtures_satisfy_source_group_identities(self):
        result = ladder.build_fixtures()
        self.assertEqual(result["format"], "nist-p224-additive-source-fixtures-v1")
        self.assertEqual(
            [fixture["name"] for fixture in result["fixtures"]],
            list(ladder.FIXTURE_ORDER),
        )
        self.assertEqual(
            result["checks"],
            {
                "all_coordinates_on_source_curve": True,
                "P_and_Q_independent_as_product_subgroup_vectors": True,
                "P_plus_Q_coordinate_identity": True,
                "two_P_coordinate_identity": True,
                "P_and_Q_in_declared_subgroup_product": True,
            },
        )
        self.assertFalse(result["fixture_construction"]["scalars_available_to_map_evaluator"])
        for fixture in result["fixtures"]:
            self.assertEqual(fixture["map_evaluator_input"], "source_argument coordinates only")
            self.assertEqual(
                fixture["source_argument_sha256"],
                ladder.json_digest(fixture["source_argument"]),
            )

    def test_fixture_mutation_is_rejected_before_map_evaluation(self):
        result = ladder.build_fixtures()
        coefficients = result["fixtures"][0]["source_argument"][0][0][0]["a"]
        coefficients[0] = "0x1" if coefficients[0] != "0x1" else "0x2"
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "fixtures.json"
            path.write_text(json.dumps(result))
            _, target, _, _, _, hashes = ladder.bridge.load_p224()
            with self.assertRaisesRegex(ValueError, "digest mismatch"):
                ladder.load_fixture_rows(path, target.field, hashes)

    def test_extraction_transcript_fails_closed(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "roots.log"
            path.write_text("__ROOT_COUNT__\n12\n")
            with self.assertRaisesRegex(ValueError, "incomplete"):
                ladder.parse_transcript(path)

    def test_existing_generic_source_system_is_unchanged(self):
        bridge_path = ROOT / "artifacts" / "p224_destination_weil_bridge.json"
        _, _, _, _, source = ladder.groebner.load_source_system(bridge_path)
        retained = json.loads(
            (ROOT / "artifacts" / "p224_signed_lift_system.json").read_text()
        )
        self.assertEqual(
            source["system_sha256"], retained["source_fixture"]["system_sha256"]
        )


if __name__ == "__main__":
    unittest.main()
