import importlib.util
import sys
import unittest
from pathlib import Path


ROOT = Path(__file__).parents[1]
SPEC = importlib.util.spec_from_file_location(
    "p224_interpolation_fit_tested", ROOT / "src" / "p224_interpolation_fit.py"
)
fit = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules[SPEC.name] = fit
SPEC.loader.exec_module(fit)


class P224InterpolationFitTests(unittest.TestCase):
    def setUp(self):
        self.field = fit.roots.additive.ft.nist.FFContext(101, (0, 1))

    def test_unique_projective_kernel(self):
        field = self.field
        rows = [
            [field.one, field.zero, -field.one],
            [field.zero, field.one, -field.one],
        ]
        rank, free_column, vector = fit.unique_projective_kernel(rows, 3, field)
        self.assertEqual(rank, 2)
        self.assertEqual(free_column, 2)
        self.assertEqual(vector, [field.one, field.one, field.one])

    def test_rank_deficiency_rejects_nonunique_model(self):
        field = self.field
        rows = [[field.one, field.zero, field.zero]]
        with self.assertRaisesRegex(ValueError, "nullity 2"):
            fit.unique_projective_kernel(rows, 3, field)


if __name__ == "__main__":
    unittest.main()
