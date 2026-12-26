"""Small pinned PyCryptoSat parity answer control."""

import sys

import pycryptosat


if len(sys.argv) != 2 or sys.argv[1] not in {"sat", "unsat"}:
    raise SystemExit("usage: ecc2k130_external_xor_control.py sat|unsat")

solver = pycryptosat.Solver(threads=1)
solver.add_xor_clause([1, 2], True)
solver.add_clause([1])
if sys.argv[1] == "unsat":
    solver.add_clause([2])
answer, model = solver.solve(time_limit=5)
expected = sys.argv[1] == "sat"
assert answer is expected, (answer, expected)
if expected:
    assert model[1] is True and model[2] is False
print(f"pycryptosat={pycryptosat.__version__} expected={sys.argv[1]} passed=true")
