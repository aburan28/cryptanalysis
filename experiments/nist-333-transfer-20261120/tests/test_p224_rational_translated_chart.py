import importlib.util
import sys
import unittest
from pathlib import Path


ROOT = Path(__file__).parents[1]
SPEC = importlib.util.spec_from_file_location(
    "p224_rational_translated_chart",
    ROOT / "src" / "p224_rational_translated_chart.py",
)
chart = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules["p224_rational_translated_chart"] = chart
SPEC.loader.exec_module(chart)


class PrimeElement:
    def __init__(self, value, field):
        self.value = int(value) % field.p
        self.field = field

    def _coerce(self, other):
        return other if isinstance(other, PrimeElement) else self.field.e(other)

    def __add__(self, other):
        return self.field.e(self.value + self._coerce(other).value)

    __radd__ = __add__

    def __neg__(self):
        return self.field.e(-self.value)

    def __sub__(self, other):
        return self + (-self._coerce(other))

    def __rsub__(self, other):
        return self._coerce(other) - self

    def __mul__(self, other):
        return self.field.e(self.value * self._coerce(other).value)

    __rmul__ = __mul__

    def inverse(self):
        return self.field.e(pow(self.value, -1, self.field.p))

    def __truediv__(self, other):
        return self * self._coerce(other).inverse()

    def __bool__(self):
        return bool(self.value)

    def __eq__(self, other):
        return self.value == self._coerce(other).value

    def as_json(self):
        return self.value


class PrimeField:
    def __init__(self, p):
        self.p = p
        self.zero = PrimeElement(0, self)
        self.one = PrimeElement(1, self)

    def e(self, value):
        return value if isinstance(value, PrimeElement) else PrimeElement(value, self)


class FixedMinorLinearAlgebraTests(unittest.TestCase):
    def setUp(self):
        self.field = PrimeField(101)
        e = self.field.e
        self.rows = [
            [e(1), e(2), e(3), e(4)],
            [e(2), e(4), e(6), e(8)],
            [e(0), e(1), e(1), e(0)],
        ]

    def test_record_and_strict_replay(self):
        recorder = chart.FixedMinorLinearAlgebra(self.field)
        basis = recorder.basis(self.rows, 4, 2, "control_basis")
        kernel = recorder.kernel(self.rows, 4, 2, "control_kernel")
        schedule = recorder.finish()
        self.assertEqual(len(basis), 2)
        self.assertEqual(len(kernel), 2)
        for vector in kernel:
            for row in self.rows:
                self.assertFalse(sum((a * b for a, b in zip(row, vector)), self.field.zero))

        replay = chart.FixedMinorLinearAlgebra(self.field, schedule)
        self.assertEqual(replay.basis(self.rows, 4, 2, "control_basis"), basis)
        replay_kernel = replay.kernel(self.rows, 4, 2, "control_kernel")
        replay.finish()
        self.assertEqual(replay_kernel, kernel)

    def test_duplicate_column_mutation_rejects(self):
        recorder = chart.FixedMinorLinearAlgebra(self.field)
        recorder.basis(self.rows, 4, 2, "control_basis")
        schedule = recorder.finish()
        mutated = chart.mutate_schedule_duplicate_column(schedule)
        replay = chart.FixedMinorLinearAlgebra(self.field, mutated)
        with self.assertRaises((ValueError, ZeroDivisionError)):
            replay.basis(self.rows, 4, 2, "control_basis")

    def test_fixed_minor_inverse_allows_evaluator_row_exchange(self):
        e = self.field.e
        reference_rows = [[e(1), e(0)], [e(0), e(1)]]
        recorder = chart.FixedMinorLinearAlgebra(self.field)
        recorder.basis(reference_rows, 2, 2, "swap_control")
        schedule = recorder.finish()

        held_out_rows = [[e(0), e(1)], [e(1), e(0)]]
        replay = chart.FixedMinorLinearAlgebra(self.field, schedule)
        self.assertEqual(
            replay.basis(held_out_rows, 2, 2, "swap_control"),
            held_out_rows,
        )
        entries = replay.finish()
        self.assertEqual(entries[0]["evaluation_row_swaps"], 1)
        self.assertTrue(entries[0]["minor_nonzero"])


if __name__ == "__main__":
    unittest.main()
