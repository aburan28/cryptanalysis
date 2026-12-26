from __future__ import annotations

import importlib.util
import sys
import unittest
from pathlib import Path


ROOT = Path(__file__).parents[1]
SPEC = importlib.util.spec_from_file_location(
    "p224_jacobian_km", ROOT / "src" / "p224_jacobian_km.py"
)
km = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules["p224_jacobian_km"] = km
SPEC.loader.exec_module(km)


class P224JacobianKhuriMakdisiTests(unittest.TestCase):
    def test_coordinate_ring_dimensions_and_quartic_reduction(self):
        field = km.bridge.ft.nist.FFContext(101, [0, 1])
        quartic = {
            (4, 0, 0): field.one,
            (0, 4, 0): field.one,
            (0, 0, 4): field.one,
        }
        ring = km.PlaneQuarticRing(field, quartic)
        self.assertEqual(len(ring.monomials(6)), 22)
        self.assertEqual(len(ring.monomials(12)), 46)
        reduced = ring.reduce_monomial((0, 0, 4))
        self.assertEqual(
            reduced,
            {(4, 0, 0): -field.one, (0, 4, 0): -field.one},
        )

    def test_rref_and_kernel_are_exact(self):
        field = km.bridge.ft.nist.FFContext(101, [0, 1])
        rows = [
            [field.e(1), field.e(2), field.e(3)],
            [field.e(2), field.e(4), field.e(6)],
        ]
        reduced = km.rref(rows, 3, field)
        nullspace = km.kernel(rows, 3, field)
        self.assertEqual(len(reduced), 1)
        self.assertEqual(len(nullspace), 2)
        self.assertTrue(
            all(km.dot(rows[0], vector, field) == field.zero for vector in nullspace)
        )

    def test_retained_divisor_builds_degree_eight_model(self):
        context = km.build_context(
            ROOT / "artifacts" / "p224_destination_weil_bridge.json",
            ROOT / "artifacts" / "p224_signed_root_verification.json",
        )
        self.assertEqual(len(context["origin"].u) - 1, 3)
        self.assertEqual(len(context["residual"].u) - 1, 5)
        self.assertEqual(len(context["base_space"]), 14)
        self.assertEqual(len(context["point_space"]), 14)

    def test_scope_does_not_promote_composition(self):
        source = (ROOT / "src" / "p224_jacobian_km.py").read_text()
        self.assertIn('"signed_orientation_verified": False', source)
        self.assertIn('"polarized_dual_composition_verified": False', source)
        self.assertIn("no global source map", source)


if __name__ == "__main__":
    unittest.main()
