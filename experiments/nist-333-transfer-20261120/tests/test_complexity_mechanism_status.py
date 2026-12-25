import importlib.util
import sys
import unittest
from pathlib import Path


MODULE = Path(__file__).parents[1] / "src" / "complexity_mechanism_status.py"
SPEC = importlib.util.spec_from_file_location("complexity_mechanism_status", MODULE)
mechanisms = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules["complexity_mechanism_status"] = mechanisms
SPEC.loader.exec_module(mechanisms)


class ComplexityMechanismStatusTests(unittest.TestCase):
    def candidate(self):
        return {
            "name": "synthetic smaller-field control",
            "mechanism_type": "smaller_base_field",
            "base_field_exponent_in_p": 1 / 3,
            "destination_solver_exponent_in_q": 1,
            "construction_exponent_in_p": 0.2,
            "transfer_exponent_in_p": 0.2,
            "recovery_exponent_in_p": 0.2,
            "subgroup_certificate": "fixture certificate",
            "algorithm_reference": "fixture algorithm",
        }

    def test_same_field_route_is_rejected(self):
        route = mechanisms.build_status()["accepted_route"]
        self.assertFalse(route["admitted"])
        self.assertEqual(route["complete_exponent_in_p"], 1.0)

    def test_synthetic_exponent_changing_control_is_admitted(self):
        result = mechanisms.assess_candidate(self.candidate())
        self.assertTrue(result["admitted"])
        self.assertLess(result["complete_exponent_in_p"], 0.5)

    def test_missing_subgroup_certificate_rejects(self):
        candidate = self.candidate()
        candidate["subgroup_certificate"] = ""
        result = mechanisms.assess_candidate(candidate)
        self.assertFalse(result["admitted"])
        self.assertIn("subgroup", result["reason"])


if __name__ == "__main__":
    unittest.main()
