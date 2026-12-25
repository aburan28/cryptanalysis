import hashlib
import importlib.util
import json
import sys
import unittest
from pathlib import Path


ROOT = Path(__file__).parents[1]
SPEC = importlib.util.spec_from_file_location(
    "p224_tian_sign_obstruction",
    ROOT / "src" / "p224_tian_sign_obstruction.py",
)
certificate = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules["p224_tian_sign_obstruction"] = certificate
SPEC.loader.exec_module(certificate)


class P224TianSignObstructionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.path = ROOT / "artifacts" / "p224_tian_sign_obstruction.json"
        cls.artifact = json.loads(cls.path.read_text())

    def test_artifact_counts_checks_and_boundaries(self):
        artifact = self.artifact
        self.assertEqual(artifact["format"], "nist-p224-tian-sign-obstruction-v1")
        self.assertEqual(artifact["curve"], "P-224")
        self.assertEqual(artifact["standing"], "producer-unverified")
        finite = artifact["finite_fiber_certificate"]
        self.assertEqual(finite["fixture_count"], 23)
        self.assertEqual(finite["ordered_root_count"], 276)
        self.assertEqual(finite["signed_lift_count"], 46)
        self.assertEqual(finite["all_reported_quotient_dimensions"], [12])
        self.assertEqual(finite["all_permutation_orbit_sizes"], [6])
        self.assertEqual(finite["destination_jacobian_rank"], 6)
        self.assertTrue(all(artifact["checks"].values()))
        separator = artifact["finite_orientation_separator"]
        self.assertTrue(separator["separates_all_retained_pairs"])
        self.assertTrue(separator["orientation_swap_negates_all_centered_values"])
        self.assertFalse(separator["global_odd_section_constructed"])
        claims = artifact["claims"]
        self.assertTrue(claims["retained_localized_two_lift_fibers_replayed"])
        self.assertTrue(claims["retained_localized_lifts_are_reduced"])
        self.assertTrue(
            claims["expensive_kummer_replay_imported_from_execution_receipt"]
        )
        self.assertFalse(claims["groebner_root_census_independently_recomputed"])
        self.assertFalse(claims["generic_degree_two_globally_verified"])
        self.assertFalse(claims["generic_sign_selected"])
        self.assertFalse(claims["exceptional_atlas_constructed"])
        self.assertFalse(claims["symbolic_global_map_verified"])
        self.assertFalse(claims["polarized_dual_composition_verified"])
        self.assertFalse(claims["complexity_reduction_established"])

    def test_one_pass_exact_gradient_control(self):
        field = certificate.bridge.ft.nist.FFContext(101, (0, 1))
        variables = [
            certificate.lift.MPoly.variable(field, index) for index in range(7)
        ]
        polynomial = (
            variables[0] ** 3 * variables[1] ** 2
            + variables[0] * variables[2] * 7
            + variables[3] ** 2 * 11
            + 13
        )
        values = [field.e(value) for value in (2, 3, 5, 7, 11, 13, 17)]
        result, gradient = certificate.value_and_gradient(polynomial, values)
        self.assertEqual(result, polynomial.evaluate(values))
        self.assertEqual(
            gradient,
            [
                field.e(3 * 2**2 * 3**2 + 7 * 5),
                field.e(2 * 2**3 * 3),
                field.e(7 * 2),
                field.e(2 * 11 * 7),
                field.zero,
                field.zero,
            ],
        )

    def test_straight_line_jet_control(self):
        field = certificate.bridge.ft.nist.FFContext(101, (0, 1))
        x = certificate.Jet.variable(field, field.e(2), 0)
        y = certificate.Jet.variable(field, field.e(3), 1)
        value = x**3 * y**2 + x * 7 + y * 11 + 13
        self.assertEqual(value.value, field.e(2**3 * 3**2 + 2 * 7 + 3 * 11 + 13))
        self.assertEqual(
            value.gradient,
            (
                field.e(3 * 2**2 * 3**2 + 7),
                field.e(2 * 2**3 * 3 + 11),
                field.zero,
                field.zero,
                field.zero,
                field.zero,
            ),
        )

    def test_input_hashes_are_current(self):
        for name, expected in self.artifact["input_sha256"].items():
            path = (
                ROOT / name
                if name.endswith(".md")
                else ROOT / "artifacts" / name
            )
            self.assertEqual(hashlib.sha256(path.read_bytes()).hexdigest(), expected)

    def test_exact_replay(self):
        replay = certificate.build_certificate(
            ROOT / "artifacts",
            ROOT / "artifacts" / "p224_symbolic_tian_graph.json",
            ROOT / "TIAN_SIGN_OBSTRUCTION_PROTOCOL.md",
            replay_receipt_path=(
                ROOT
                / "artifacts"
                / self.artifact["execution_receipt"]["source"]
            ),
            local_cache_dir=(
                ROOT / "runs" / "tian-sign-obstruction" / "local-cache"
            ),
        )
        self.assertEqual(replay, self.artifact)


if __name__ == "__main__":
    unittest.main()
