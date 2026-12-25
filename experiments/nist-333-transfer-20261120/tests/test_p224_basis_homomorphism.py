import hashlib
import importlib.util
import json
import sys
import unittest
from pathlib import Path


ROOT = Path(__file__).parents[1]
SPEC = importlib.util.spec_from_file_location(
    "p224_basis_homomorphism",
    ROOT / "src" / "p224_basis_homomorphism.py",
)
certificate = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules["p224_basis_homomorphism"] = certificate
SPEC.loader.exec_module(certificate)


class P224BasisHomomorphismTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.path = ROOT / "artifacts" / "p224_basis_homomorphism.json"
        cls.artifact = json.loads(cls.path.read_text())

    def test_artifact_counts_checks_mutations_and_boundaries(self):
        artifact = self.artifact
        self.assertEqual(artifact["format"], "nist-p224-basis-homomorphism-v1")
        self.assertEqual(artifact["curve"], "P-224")
        self.assertEqual(artifact["standing"], "producer-unverified")
        finite = artifact["finite_homomorphism_certificate"]
        self.assertEqual(finite["fixture_count"], 23)
        self.assertEqual(finite["basis_fixture_count"], 3)
        self.assertEqual(finite["nonbasis_fixture_count"], 20)
        self.assertEqual(len(finite["fixtures"]), 23)
        self.assertEqual(
            len({row["name"] for row in finite["fixtures"]}),
            23,
        )
        self.assertTrue(
            all(row["selected_match_unique"] for row in finite["fixtures"])
        )
        self.assertTrue(
            all(
                row["alternate_negative_match_unique"]
                for row in finite["fixtures"]
            )
        )
        self.assertTrue(all(artifact["checks"].values()))
        for mutation in artifact["mutation_controls"].values():
            self.assertEqual(mutation["matches"], [])
            self.assertTrue(mutation["rejected"])
        for boundary in (
            "global_source_map_verified",
            "exceptional_fibers_verified",
            "selected_kernel_verified",
            "polarized_dual_composition_verified",
            "complexity_reduction_established",
        ):
            self.assertFalse(artifact[boundary])

    def test_source_coefficients_reconstruct_every_fixture(self):
        source = self.artifact["source_basis"]
        self.assertEqual(source["names"], ["P", "Q", "R"])
        self.assertEqual(source["integer_determinant"], -18)
        self.assertTrue(source["determinant_is_unit_mod_subgroup_order"])
        modulus = int(source["subgroup_order"], 0)
        columns = source["construction_scalar_columns"]
        matrix = [
            [columns[column][row] for column in range(3)]
            for row in range(3)
        ]
        self.assertEqual(certificate.determinant3(matrix), -18)
        for row in self.artifact["finite_homomorphism_certificate"]["fixtures"]:
            self.assertEqual(
                certificate.source_reconstruction(
                    matrix,
                    row["basis_coefficients"],
                    modulus,
                ),
                tuple(value % modulus for value in row["construction_scalars"]),
            )

    def test_input_hashes_are_current(self):
        for name, expected in self.artifact["input_sha256"].items():
            path = (
                ROOT / name
                if name.endswith(".md")
                else ROOT / "artifacts" / name
            )
            self.assertEqual(hashlib.sha256(path.read_bytes()).hexdigest(), expected)

    def test_small_modular_solver_control(self):
        matrix = [[1, 3, 11], [2, 5, 13], [4, 7, 17]]
        modulus = 101
        target = certificate.source_reconstruction(matrix, (2, -1, 3), modulus)
        solved = certificate.solve_modular(matrix, target, modulus)
        centered = tuple(certificate.centered(value, modulus) for value in solved)
        self.assertEqual(centered, (2, -1, 3))


if __name__ == "__main__":
    unittest.main()
