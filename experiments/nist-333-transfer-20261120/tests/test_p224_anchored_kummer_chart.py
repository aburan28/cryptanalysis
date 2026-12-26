import importlib.util
import json
import shutil
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).parents[1]
SPEC = importlib.util.spec_from_file_location(
    "p224_anchored_kummer_chart",
    ROOT / "src" / "p224_anchored_kummer_chart.py",
)
chart = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules["p224_anchored_kummer_chart"] = chart
SPEC.loader.exec_module(chart)


class AnchoredKummerChartTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.protocol = ROOT / "P224_ANCHORED_KUMMER_SIGN_PROTOCOL.md"
        cls.built = chart.build_certificate(ROOT / "artifacts", cls.protocol)
        cls.committed = json.loads(
            (ROOT / "artifacts" / "p224_anchored_kummer_chart.json").read_text()
        )

    def test_committed_certificate_replays(self):
        self.assertEqual(
            self.built["certificate_sha256"],
            self.committed["certificate_sha256"],
        )
        for key, value in self.built.items():
            if key != "measured_wall_seconds":
                self.assertEqual(value, self.committed[key])

    def test_frozen_coverage_and_fallbacks(self):
        atlas = self.built["finite_atlas"]
        self.assertEqual(atlas["fixture_count"], 23)
        self.assertEqual(
            atlas["coverage_by_signed_anchor"],
            {"+P": 12, "-P": 8, "-P_plus_Q_plus_R": 1, "-Q": 2},
        )
        self.assertEqual(len(atlas["edges"]), 23)
        self.assertTrue(all(row["unique_sign_deduced"] for row in atlas["edges"]))
        isolated = next(
            row for row in atlas["edges"]
            if row["fixture_coefficients"] == [2, 2, 1]
        )
        self.assertEqual(isolated["anchor"], "P_plus_Q_plus_R")
        self.assertEqual(isolated["anchor_sign"], -1)
        self.assertEqual(isolated["neighbor_coefficients"], [1, 1, 0])

    def test_every_edge_is_a_coefficient_identity(self):
        for row in self.built["finite_atlas"]["edges"]:
            actual = chart.vector_add(
                row["fixture_coefficients"],
                {
                    "P": (1, 0, 0),
                    "Q": (0, 1, 0),
                    "R": (0, 0, 1),
                    "P_plus_Q_plus_R": (1, 1, 1),
                }[row["anchor"]],
                row["anchor_sign"],
            )
            self.assertEqual(actual, tuple(row["neighbor_coefficients"]))

    def test_claim_boundaries_remain_false(self):
        self.assertTrue(self.built["subgroup"]["two_is_a_unit_mod_order"])
        self.assertTrue(self.built["subgroup"]["three_is_a_unit_mod_order"])
        self.assertEqual(self.built["subgroup"]["source_basis_determinant"], -18)
        self.assertTrue(
            self.built["subgroup"][
                "source_basis_determinant_is_a_unit_mod_order"
            ]
        )
        self.assertTrue(self.built["finite_anchored_sign_atlas_verified"])
        self.assertFalse(self.built["fresh_destination_arithmetic_executed"])
        self.assertFalse(self.built["symbolic_global_map_verified"])
        self.assertFalse(self.built["generic_two_lift_structure_verified"])
        self.assertFalse(self.built["exceptional_fibers_verified"])
        self.assertFalse(self.built["selected_kernel_verified"])
        self.assertFalse(self.built["polarized_dual_composition_verified"])
        self.assertFalse(self.built["complexity_reduction_established"])

    def test_mutations_are_rejected(self):
        controls = self.built["mutation_controls"]
        self.assertEqual(len(controls), 3)
        self.assertTrue(all(row["rejected"] for row in controls.values()))

    def test_input_hash_mutation_is_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            copied = Path(directory)
            for filename in chart.EXPECTED_INPUT_SHA256:
                shutil.copy2(ROOT / "artifacts" / filename, copied / filename)
            path = copied / "p224_basis_homomorphism.json"
            path.write_bytes(path.read_bytes() + b"\n")
            with self.assertRaisesRegex(ValueError, "input hash drift"):
                chart.build_certificate(copied, self.protocol)


if __name__ == "__main__":
    unittest.main()
