import hashlib
import json
import unittest
from pathlib import Path


ROOT = Path(__file__).parents[1]
ARTIFACTS = ROOT / "artifacts"


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def json_digest(value):
    payload = json.dumps(value, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(payload.encode()).hexdigest()


class P224SignedOrientationTests(unittest.TestCase):
    def test_orbit_representatives_are_bound_to_the_root_extraction(self):
        root = json.loads((ARTIFACTS / "p224_signed_root.json").read_text())
        orbits = json.loads(
            (ARTIFACTS / "p224_signed_divisor_orbits.json").read_text()
        )
        self.assertEqual(orbits["signed_root_sha256"], sha256(ARTIFACTS / "p224_signed_root.json"))
        self.assertEqual(orbits["root_sha256"], root["root_sha256"])
        self.assertEqual(orbits["all_roots_sha256"], root["all_roots_sha256"])
        self.assertEqual(orbits["root_count"], 12)
        self.assertEqual(len(orbits["divisor_orbits"]), 2)
        all_indices = []
        for orbit in orbits["divisor_orbits"]:
            self.assertEqual(orbit["ordered_root_count"], 6)
            self.assertEqual(len(orbit["ordered_root_indices"]), 6)
            self.assertEqual(
                orbit["representative_root_index"],
                orbit["ordered_root_indices"][0],
            )
            self.assertEqual(
                orbit["divisor_sha256"],
                json_digest(orbit["representative_divisor"]),
            )
            all_indices.extend(orbit["ordered_root_indices"])
        self.assertEqual(sorted(all_indices), list(range(1, 13)))

    def test_exact_orientation_certificate(self):
        certificate = json.loads(
            (ARTIFACTS / "p224_signed_orientation.json").read_text()
        )
        self.assertEqual(
            certificate["format"], "nist-p224-tian-signed-orientation-v1"
        )
        self.assertEqual(certificate["standing"], "producer-unverified")
        self.assertTrue(certificate["signed_orientation_verified"])
        self.assertFalse(certificate["polarized_dual_composition_verified"])
        self.assertTrue(all(certificate["checks"].values()))
        self.assertFalse(
            certificate["sign_convention"]["global_source_map_verified"]
        )
        for name, digest in certificate["input_sha256"].items():
            self.assertEqual(digest, sha256(ARTIFACTS / name))

    def test_verifier_keeps_global_composition_out_of_scope(self):
        source = (ROOT / "src" / "p224_signed_orientation.py").read_text()
        self.assertIn('"signed_orientation_verified": True', source)
        self.assertIn('"polarized_dual_composition_verified": False', source)
        self.assertIn("changed divisor coefficient was not rejected", source)
        self.assertIn("the second Tian orbit is not the selected class inverse", source)


if __name__ == "__main__":
    unittest.main()
