import importlib.util
import hashlib
import json
import shutil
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

VERIFY_SPEC = importlib.util.spec_from_file_location(
    "p224_additive_verify", ROOT / "src" / "p224_additive_verify.py"
)
verify = importlib.util.module_from_spec(VERIFY_SPEC)
assert VERIFY_SPEC.loader is not None
sys.modules["p224_additive_verify"] = verify
VERIFY_SPEC.loader.exec_module(verify)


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

    def test_additive_verifier_rejects_mutated_root_certificate(self):
        names = [
            "p224_additive_root_p.json",
            "p224_additive_root_q.json",
            "p224_additive_root_p_plus_q.json",
            "p224_additive_root_two_p.json",
        ]
        with tempfile.TemporaryDirectory() as directory:
            roots_dir = Path(directory)
            for name in names:
                shutil.copyfile(ROOT / "artifacts" / name, roots_dir / name)
            q_path = roots_dir / "p224_additive_root_q.json"
            q = json.loads(q_path.read_text())
            q["root_count"] = 11
            q_path.write_text(json.dumps(q))
            with self.assertRaisesRegex(ValueError, "unqualified additive root"):
                verify.load_inputs(
                    ROOT / "artifacts" / "p224_destination_weil_bridge.json",
                    ROOT / "artifacts" / "p224_additive_source_fixtures.json",
                    ROOT / "artifacts" / "p224_additive_tian_systems.json",
                    roots_dir,
                    ROOT / "artifacts" / "p224_signed_orientation.json",
                )

    def test_additive_verifier_preserves_global_obligations(self):
        source = (ROOT / "src" / "p224_additive_verify.py").read_text()
        self.assertIn('"global_source_map_verified": False', source)
        self.assertIn('"exceptional_fibers_verified": False', source)
        self.assertIn('"polarized_dual_composition_verified": False', source)
        self.assertIn('"complexity_reduction_established": False', source)

    def test_additive_destination_ladder_artifact_is_hash_bound_and_scoped(self):
        artifact = json.loads(
            (ROOT / "artifacts" / "p224_additive_ladder.json").read_text()
        )
        self.assertEqual(
            artifact["format"], "nist-p224-additive-destination-ladder-v1"
        )
        self.assertTrue(artifact["additive_fixture_ladder_verified"])
        self.assertTrue(all(artifact["checks"].values()))
        self.assertFalse(artifact["global_source_map_verified"])
        self.assertFalse(artifact["exceptional_fibers_verified"])
        self.assertFalse(artifact["polarized_dual_composition_verified"])
        self.assertFalse(artifact["complexity_reduction_established"])
        for name, expected in artifact["input_sha256"].items():
            path = ROOT / "artifacts" / name
            self.assertEqual(hashlib.sha256(path.read_bytes()).hexdigest(), expected)


if __name__ == "__main__":
    unittest.main()
