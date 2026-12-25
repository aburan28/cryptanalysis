import importlib.util
import json
import sys
import tempfile
import unittest
from pathlib import Path


MODULE = Path(__file__).parents[1] / "src" / "independent_frobenius_verifier.py"
SPEC = importlib.util.spec_from_file_location("independent_frobenius_verifier", MODULE)
verifier = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules["independent_frobenius_verifier"] = verifier
SPEC.loader.exec_module(verifier)


class IndependentFrobeniusVerifierTests(unittest.TestCase):
    def test_newton_round_trip_on_cube_of_elliptic_polynomial(self):
        p, trace = 101, -7
        expected = [
            1,
            -3 * trace,
            3 * (p + trace * trace),
            -(trace**3 + 6 * p * trace),
            3 * p * (p + trace * trace),
            -3 * trace * p * p,
            p**3,
        ]
        counts = verifier.counts_from_l_polynomial(p, expected)
        self.assertEqual(verifier.reconstruct_l_polynomial(p, counts), expected)

    def test_mutated_count_changes_a_coefficient(self):
        p, coefficients = 101, [1, 21, 450, 4585, 45450, 214221, 1030301]
        counts = verifier.counts_from_l_polynomial(p, coefficients)
        counts[1] += 1
        with self.assertRaises(ValueError):
            verifier.reconstruct_l_polynomial(p, counts)

    def test_certificate_requires_independent_method_and_hashes(self):
        bad = {
            "format": "genus3-independent-point-counts-v1",
            "field_prime": "101",
            "method": "theta reconstruction",
            "curve_point_counts": [
                {"extension_degree": k, "count": 1} for k in (1, 2, 3)
            ],
        }
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "bad.json"
            path.write_text(json.dumps(bad))
            with self.assertRaises(ValueError):
                verifier.parse_count_certificate(path)

    def test_direct_count_schema_accepts_bound_hashes(self):
        certificate = {
            "format": "genus3-independent-point-counts-v1",
            "field_prime": "101",
            "genus": 3,
            "method": "direct_curve_point_count",
            "curve_point_counts": [
                {"extension_degree": k, "count": 101**k + 1} for k in (1, 2, 3)
            ],
            "curve_artifact_sha256": "a" * 64,
            "counter_program_sha256": "b" * 64,
            "raw_output_sha256": "c" * 64,
        }
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "counts.json"
            path.write_text(json.dumps(certificate))
            parsed, p, counts = verifier.parse_count_certificate(path)
            self.assertEqual(parsed["method"], "direct_curve_point_count")
            self.assertEqual(p, 101)
            self.assertEqual(set(counts), {1, 2, 3})


if __name__ == "__main__":
    unittest.main()
