import importlib.util
import sys
import unittest
from pathlib import Path


MODULE = Path(__file__).parents[1] / "src" / "export_p224_sage_jacobian.py"
SPEC = importlib.util.spec_from_file_location("export_p224_sage_jacobian", MODULE)
exporter = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules["export_p224_sage_jacobian"] = exporter
SPEC.loader.exec_module(exporter)


class P224SageJacobianExporterTests(unittest.TestCase):
    def test_program_binds_accepted_quartic_and_contacts(self):
        program = exporter.build_sage_program()
        curve, _prerequisites, p, points = exporter.load_inputs()
        self.assertIn(f"Fp = GF({p})", program)
        self.assertIn("C = Curve(F, P2)", program)
        self.assertIn("D0 = 7*b1", program)
        self.assertIn("model=\"km_large\"", program)
        for point in points.values():
            self.assertIn(", ".join(str(value) for value in point), program)
        for row in curve["terms"]:
            self.assertIn(f"Fp({int(row['coefficient']) % p})", program)

    def test_program_exercises_actual_group_law_and_is_fail_closed(self):
        program = exporter.build_sage_program()
        for fragment in (
            "delta + (-delta) == zero",
            "2*delta == delta + delta",
            "delta.addflip(delta)",
            "G.point(delta.divisor()) == delta",
            "not_qualified",
        ):
            self.assertIn(fragment, program)
        self.assertNotIn('"source point map": True', program)


if __name__ == "__main__":
    unittest.main()
