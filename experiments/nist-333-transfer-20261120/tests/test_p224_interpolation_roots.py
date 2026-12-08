import importlib.util
import json
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).parents[1]
SPEC = importlib.util.spec_from_file_location(
    "p224_interpolation_roots_tested", ROOT / "src" / "p224_interpolation_roots.py"
)
roots = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules[SPEC.name] = roots
SPEC.loader.exec_module(roots)


class P224InterpolationRootTests(unittest.TestCase):
    def paths(self, metadata=None):
        return (
            metadata or ROOT / "artifacts" / "p224_interpolation_tian_systems.json",
            ROOT / "artifacts" / "p224_destination_weil_bridge.json",
            ROOT / "artifacts" / "p224_additive_source_fixtures.json",
            ROOT / "artifacts" / "p224_interpolation_status.json",
            ROOT / "artifacts" / "p224_interpolation_source_fixtures.json",
            ROOT / "INTERPOLATION_FIXTURE_PROTOCOL.md",
        )

    def test_committed_metadata_validates_in_frozen_order(self):
        _metadata, rows = roots.validate_metadata(*self.paths())
        self.assertEqual(list(rows), list(roots.FIXTURE_ORDER))

    def test_changed_protocol_binding_is_rejected(self):
        payload = json.loads(self.paths()[0].read_text())
        payload["protocol_sha256"] = "0" * 64
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "metadata.json"
            path.write_text(json.dumps(payload))
            with self.assertRaisesRegex(ValueError, "unqualified"):
                roots.validate_metadata(*self.paths(path))

    def test_coefficient_field_transcript_is_dimension_checked(self):
        coefficient = ",".join(["0"] * 6)
        value = ";".join([coefficient] * 7)
        lines = ["__QUOTIENT_DIMENSION__", "12"]
        lines.extend(f"ROOT[{index}]={value}" for index in range(1, 13))
        lines.extend(["__ROOT_COUNT__", "12"])
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "roots.log"
            path.write_text("\n".join(lines) + "\n")
            field_kind, modulus, decoded = roots.parse_transcript(path)
        self.assertEqual(field_kind, "coefficient")
        self.assertIsNone(modulus)
        self.assertEqual(len(decoded), 12)
        self.assertTrue(all(len(row) == 7 for row in decoded))

    def test_wrong_coefficient_width_is_rejected(self):
        coefficient = ",".join(["0"] * 5)
        value = ";".join([coefficient] * 7)
        lines = ["__QUOTIENT_DIMENSION__", "12"]
        lines.extend(f"ROOT[{index}]={value}" for index in range(1, 13))
        lines.extend(["__ROOT_COUNT__", "12"])
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "roots.log"
            path.write_text("\n".join(lines) + "\n")
            with self.assertRaisesRegex(ValueError, "dimensions"):
                roots.parse_transcript(path)

    def test_cubic_field_transcript_is_dimension_checked(self):
        base_coefficient = ",".join(["0"] * 6)
        extension_value = ",".join(["0"] * 18)
        root = ";".join([extension_value] * 7)
        modulus = ";".join([base_coefficient] * 4)
        lines = [
            "__QUOTIENT_DIMENSION__",
            "12",
            "__ROOT_FIELD_DEGREE_OVER_COEFFICIENT_FIELD__",
            "3",
            "__ROOT_FIELD_MODULUS__",
            modulus,
        ]
        lines.extend(f"ROOT[{index}]={root}" for index in range(1, 13))
        lines.extend(["__ROOT_COUNT__", "12"])
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "roots.log"
            path.write_text("\n".join(lines) + "\n")
            field_kind, parsed_modulus, decoded = roots.parse_transcript(path)
        self.assertEqual(field_kind, "cubic")
        self.assertEqual(len(parsed_modulus), 4)
        self.assertEqual(len(decoded), 12)
        self.assertTrue(all(len(value) == 18 for row in decoded for value in row))

    def test_cubic_descent_rejects_nonbase_coefficient(self):
        base = roots.additive.ft.nist.FFContext(101, (0, 1))
        extension = roots.additive.ft.CubicContext(
            base, (base.one, base.zero, base.zero, base.one)
        )
        decoded = {"extension_degree": 3}
        self.assertEqual(
            roots.descend_value(extension.e([7, 0, 0]), decoded), base.e(7)
        )
        with self.assertRaisesRegex(ValueError, "does not descend"):
            roots.descend_value(extension.e([7, 1, 0]), decoded)

    def test_cubic_extension_accepts_a_cubic_base_element(self):
        prime = roots.additive.ft.nist.FFContext(101, (0, 1))
        inner = roots.additive.ft.CubicContext(
            prime, (prime.one, prime.zero, prime.zero, prime.one)
        )
        outer = roots.additive.ft.CubicContext(
            inner, (inner.one, inner.zero, inner.zero, inner.one)
        )
        lifted = outer.e(inner.generator)
        self.assertEqual(lifted.coeffs[0], inner.generator)
        self.assertEqual(lifted.coeffs[1:], (inner.zero, inner.zero))


if __name__ == "__main__":
    unittest.main()
