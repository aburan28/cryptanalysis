import copy
import hashlib
import importlib.util
import json
import sys
import unittest
from pathlib import Path


ROOT = Path(__file__).parents[1]
SPEC = importlib.util.spec_from_file_location(
    "p224_generic_two_lift", ROOT / "src" / "p224_generic_two_lift.py"
)
generic = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules["p224_generic_two_lift"] = generic
SPEC.loader.exec_module(generic)


class P224GenericTwoLiftTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.path = ROOT / "artifacts" / "p224_generic_two_lift.json"
        cls.artifact = json.loads(cls.path.read_text())

    def test_artifact_claim_and_boundaries(self):
        artifact = self.artifact
        self.assertEqual(
            artifact["format"], "nist-p224-generic-two-lift-certificate-v1"
        )
        self.assertEqual(artifact["curve"], "P-224")
        self.assertEqual(artifact["standing"], "producer-unverified")
        self.assertTrue(all(artifact["checks"].values()))
        proof = artifact["generic_fiber_proof"]
        self.assertFalse(proof["uses_finite_root_census_to_infer_degree"])
        self.assertEqual(proof["generic_symmetric_divisor_fiber_cardinality"], 2)
        self.assertEqual(proof["generic_ordered_root_fiber_cardinality"], 12)
        self.assertEqual(proof["generic_classes"], ["D", "-D"])
        self.assertTrue(artifact["generic_two_lift_structure_verified"])
        self.assertFalse(artifact["generic_sign_selected"])
        self.assertFalse(artifact["rational_translated_kummer_formula_verified"])
        self.assertFalse(artifact["exceptional_atlas_constructed"])
        self.assertFalse(artifact["selected_kernel_in_signed_backend_verified"])
        self.assertFalse(artifact["polarized_dual_composition_verified"])
        self.assertFalse(artifact["complexity_reduction_established"])

    def test_symbolic_chart_identity(self):
        identity = generic.chart_identity()
        self.assertTrue(identity["linear_identity_zero"])
        self.assertTrue(identity["square_identity_zero"])
        self.assertEqual(identity["omega_squared"], "v2^2*disc(U)")

    def test_metadata_mutations_reject(self):
        values = generic.load_inputs(ROOT / "artifacts")
        non_isotropic = copy.deepcopy(values)
        kernel = non_isotropic["evidence.json"]["curves"]["P-224"]["kernel"]
        kernel["symplectic_gram_mod_3"][0][1] = 1
        with self.assertRaisesRegex(ValueError, "maximal isotropic"):
            generic.validate_metadata(non_isotropic)

        missing_disc = copy.deepcopy(values)
        factors = missing_disc["p224_symbolic_tian_graph.json"][
            "main_chart_graph_presentation"
        ]["localization_factors"]
        factors.remove("disc(U)")
        with self.assertRaisesRegex(ValueError, "nonempty main chart"):
            generic.validate_metadata(missing_disc)

        missing_v2 = copy.deepcopy(values)
        factors = missing_v2["p224_symbolic_tian_graph.json"][
            "main_chart_graph_presentation"
        ]["localization_factors"]
        factors.remove("v2")
        with self.assertRaisesRegex(ValueError, "nonempty main chart"):
            generic.validate_metadata(missing_v2)

    def test_input_hashes_are_current(self):
        for name, expected in self.artifact["input_sha256"].items():
            path = ROOT / (name if name.endswith(".md") else f"artifacts/{name}")
            self.assertEqual(hashlib.sha256(path.read_bytes()).hexdigest(), expected)

    def test_exact_replay(self):
        replay = generic.build_certificate(
            ROOT / "artifacts", ROOT / "P224_GENERIC_TWO_LIFT_PROTOCOL.md"
        )
        self.assertEqual(replay, self.artifact)


if __name__ == "__main__":
    unittest.main()
