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

DUAL_SPEC = importlib.util.spec_from_file_location(
    "polarized_dual_verifier", ROOT / "src" / "polarized_dual_verifier.py"
)
dual = importlib.util.module_from_spec(DUAL_SPEC)
assert DUAL_SPEC.loader is not None
sys.modules["polarized_dual_verifier"] = dual
DUAL_SPEC.loader.exec_module(dual)


class ToyDualBackend:
    """A=(Z/7)x(Z/3)^3 -> B=Z/7 positive composition control."""

    def __init__(self, mutation=None):
        self.mutation = mutation

    def curve(self):
        return "P-256"

    def correspondence_sha256(self):
        return "toy-correspondence"

    def capabilities(self):
        return {name: True for name in dual.CAPABILITIES} | {"kummer_only": False}

    def source_zero(self):
        return (0, 0, 0, 0)

    def destination_zero(self):
        return 0

    def decode_source(self, value):
        return (value[0] % 7, value[1] % 3, value[2] % 3, value[3] % 3)

    def decode_destination(self, value):
        return value % 7

    def source_equal(self, left, right):
        return left == right

    def destination_equal(self, left, right):
        return left == right

    def source_add(self, left, right):
        return (
            (left[0] + right[0]) % 7,
            (left[1] + right[1]) % 3,
            (left[2] + right[2]) % 3,
            (left[3] + right[3]) % 3,
        )

    def destination_add(self, left, right):
        return (left + right) % 7

    def forward(self, source):
        if self.mutation == "correspondence-coefficient":
            return (source[0] + source[1]) % 7
        if self.mutation == "source-support":
            return (source[0] + source[2]) % 7
        return source[0]

    def transpose(self, destination):
        if self.mutation == "recovered-fiber-coordinate":
            return ((3 * destination) % 7, 1, 0, 0)
        return ((3 * destination) % 7, 0, 0, 0)

    def verify_kernel_exact(self, kernel):
        expected = {(0, a, b, c) for a in range(3) for b in range(3) for c in range(3)}
        return set(kernel) == expected

    def mutated_backend(self, mutation):
        return ToyDualBackend(mutation)


def toy_dual_payload():
    source_categories = sorted(dual.SOURCE_CASES)
    destination_categories = sorted(dual.DESTINATION_CASES)
    return {
        "format": dual.FORMAT,
        "curve": "P-256",
        "backend_module_sha256": "toy-module",
        "correspondence_sha256": "toy-correspondence",
        "kernel": [[0, a, b, c] for a in range(3) for b in range(3) for c in range(3)],
        "source_fixtures": [
            {"name": category, "category": category, "element": [index % 7, index % 3, 0, 0]}
            for index, category in enumerate(source_categories)
        ],
        "destination_fixtures": [
            {"name": category, "category": category, "element": index % 7}
            for index, category in enumerate(destination_categories)
        ],
        "mutation_controls": sorted(dual.MUTATIONS),
    }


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

    def test_p224_loader_fails_closed_without_verification_artifact(self):
        with self.assertRaisesRegex(ValueError, "marking verification artifact is unavailable"):
            bridge.load_p224(ROOT / "artifacts" / "does-not-exist.json")

    def test_sparse_lift_polynomial_evaluation(self):
        f = self.field.e
        x = lift.MPoly.variable(self.field, 0)
        y = lift.MPoly.variable(self.field, 1)
        polynomial = (x + 2 * y) ** 2 - x * x
        values = [f(3), f(5)] + [f(0)] * 5
        self.assertEqual(polynomial.evaluate(values), f(59))
        self.assertTrue(polynomial.terms)

    def test_exact_root_check_rejects_mutation(self):
        f = self.field.e
        values = [f(index + 1) for index in range(7)]
        equations = [lift.MPoly.variable(self.field, index) - values[index] for index in range(7)]
        self.assertEqual(lift.require_exact_root(equations, values), [f(0)] * 7)
        changed = list(values)
        changed[6] += f(1)
        with self.assertRaisesRegex(ValueError, "equation 6"):
            lift.require_exact_root(equations, changed)

    def test_signed_lift_field_metadata_is_self_contained(self):
        fp3 = bridge.ft.nist.FFContext(5, [2, 0, 0, 1])
        field = bridge.ft.nist.QuadContext(fp3, fp3.e([1, 1, 0]))
        metadata = lift.field_metadata(field)
        self.assertEqual(metadata["prime"], "0x5")
        self.assertEqual(metadata["cubic_modulus_low_to_high"], ["0x2", "0x0", "0x0", "0x1"])
        self.assertEqual(metadata["quadratic_radicand_fp3"], ["0x1", "0x1", "0x0"])

    def test_polarized_dual_checker_uses_both_group_laws(self):
        result = dual.verify_certificate(toy_dual_payload(), ToyDualBackend(), "toy-module")
        self.assertEqual(result["kernel_elements"], 27)
        self.assertEqual(result["source_composition_checks"], 6)
        self.assertEqual(result["destination_composition_checks"], 6)

    def test_polarized_dual_checker_rejects_kummer_only_backend(self):
        backend = ToyDualBackend()
        backend.capabilities = lambda: {name: True for name in dual.CAPABILITIES} | {"kummer_only": True}
        with self.assertRaisesRegex(ValueError, "Kummer-only"):
            dual.verify_certificate(toy_dual_payload(), backend, "toy-module")

    def test_polarized_dual_checker_rejects_inert_mutation(self):
        backend = ToyDualBackend()
        backend.mutated_backend = lambda mutation: ToyDualBackend()
        with self.assertRaisesRegex(ValueError, "accepted mutation"):
            dual.verify_certificate(toy_dual_payload(), backend, "toy-module")

    def test_polarized_dual_checker_rejects_all_zero_fixtures(self):
        payload = toy_dual_payload()
        for fixture in payload["source_fixtures"]:
            fixture["element"] = [0, 0, 0, 0]
        for fixture in payload["destination_fixtures"]:
            fixture["element"] = 0
        with self.assertRaisesRegex(ValueError, "all zero"):
            dual.verify_certificate(payload, ToyDualBackend(), "toy-module")


if __name__ == "__main__":
    unittest.main()
