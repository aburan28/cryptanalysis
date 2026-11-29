from __future__ import annotations

import importlib.util
import sys
import unittest
from pathlib import Path


ROOT = Path(__file__).parents[1]
SPEC = importlib.util.spec_from_file_location(
    "destination_weil_bridge", ROOT / "src" / "destination_weil_bridge.py"
)
bridge = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules["destination_weil_bridge"] = bridge
SPEC.loader.exec_module(bridge)

LIFT_SPEC = importlib.util.spec_from_file_location(
    "signed_divisor_lift", ROOT / "src" / "signed_divisor_lift.py"
)
lift = importlib.util.module_from_spec(LIFT_SPEC)
assert LIFT_SPEC.loader is not None
sys.modules["signed_divisor_lift"] = lift
LIFT_SPEC.loader.exec_module(lift)


class DestinationWeilBridgeUnitTests(unittest.TestCase):
    def setUp(self):
        self.field = bridge.ft.nist.FFContext(101, [0, 1])

    def test_polynomial_exact_division_and_inverse(self):
        f = self.field.e
        modulus = [f(1), f(0), f(1)]
        value = [f(2), f(1)]
        product = bridge.pmul(value, [f(4), f(3)])
        quotient, remainder = bridge.pdivmod(product, value)
        self.assertEqual(quotient, [f(4), f(3)])
        self.assertEqual(remainder, [])
        inverse = bridge.pinverse(value, modulus)
        self.assertEqual(bridge.pmod(bridge.pmul(value, inverse), modulus), [f(1)])

    def test_characteristic_encoding_and_odd_count(self):
        engine = bridge.ft.P224ThetaEngine
        for code in range(64):
            self.assertEqual(bridge.characteristic_code(engine.char_from_index(code)), code)
        self.assertEqual(sum(bridge.theta_parity(code) for code in range(64)), 28)

    def test_affine_curve_evaluation_keeps_projective_z_terms(self):
        f = self.field.e
        quartic = {(0, 0, 4): f(1), (1, 0, 3): f(2)}
        target = bridge.TargetWeil(
            self.field,
            quartic,
            {},
            0,
            ((f(1), f(0), f(0)), (f(0), f(1), f(0))),
        )
        self.assertEqual(target.curve_value([f(3)], [f(0)]), [f(7)])

    def test_p224_missing_marking_is_documented(self):
        protocol = (ROOT / "DESTINATION_WEIL_BRIDGE_PROTOCOL.md").read_text()
        self.assertIn("P-224 therefore remains blocked", protocol)
        self.assertIn("not allowed to borrow P-256's bitangent marking", protocol)

    def test_sparse_lift_polynomial_evaluation(self):
        f = self.field.e
        x = lift.MPoly.variable(self.field, 0)
        y = lift.MPoly.variable(self.field, 1)
        polynomial = (x + 2 * y) ** 2 - x * x
        values = [f(3), f(5)] + [f(0)] * 5
        self.assertEqual(polynomial.evaluate(values), f(59))
        self.assertTrue(polynomial.terms)


if __name__ == "__main__":
    unittest.main()
