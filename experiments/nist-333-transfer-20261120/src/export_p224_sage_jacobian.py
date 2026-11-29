#!/usr/bin/env python3
"""Generate a Sage handoff for arithmetic on the accepted P-224 quartic.

The generated program uses Sage's maintained Khuri--Makdisi implementation.
Generating the program is a developer action; only a successful Sage receipt
can qualify the arithmetic backend on the NIST quartic.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path


ROOT = Path(__file__).parents[1]
CURVE_PATH = ROOT / "artifacts" / "p224_descended_quartic.json"
PREREQUISITE_PATH = ROOT / "artifacts" / "p224_jacobian_prerequisites.json"
DEFAULT_OUTPUT = ROOT / "handoff" / "p224_jacobian_km.sage"


def monomial(exponents: tuple[int, int, int]) -> str:
    factors = []
    for variable, exponent in zip(("X", "Y", "Z"), exponents):
        if exponent == 1:
            factors.append(variable)
        elif exponent > 1:
            factors.append(f"{variable}^{exponent}")
    return "*".join(factors) or "1"


def load_inputs(
    curve_path: Path = CURVE_PATH,
    prerequisite_path: Path = PREREQUISITE_PATH,
):
    curve = json.loads(curve_path.read_text())
    prerequisites = json.loads(prerequisite_path.read_text())
    p = int(curve["field"]["p"])
    if p != int(prerequisites["field_prime"]):
        raise ValueError("curve and prerequisite field primes disagree")
    if not prerequisites["verification"]["all_checks_pass"]:
        raise ValueError("the rational-base-divisor prerequisite did not pass")
    points = {
        row["name"]: tuple(int(value) for value in row["projective_xyz"])
        for row in prerequisites["points"]
    }
    if set(points) != {"P1", "P2"}:
        raise ValueError("expected exactly the retained P1 and P2 contacts")
    return curve, prerequisites, p, points


def build_sage_program(
    curve_path: Path = CURVE_PATH,
    prerequisite_path: Path = PREREQUISITE_PATH,
) -> str:
    curve, _prerequisites, p, points = load_inputs(curve_path, prerequisite_path)
    terms = []
    for row in curve["terms"]:
        coefficient = int(row["coefficient"]) % p
        exponents = tuple(int(value) for value in row["exponents_xyz"])
        terms.append(f"Fp({coefficient})*{monomial(exponents)}")
    equation = " + ".join(terms)
    p1 = ", ".join(str(value) for value in points["P1"])
    p2 = ", ".join(str(value) for value in points["P2"])
    return f'''# Generated from artifacts/p224_descended_quartic.json and
# artifacts/p224_jacobian_prerequisites.json.  Run with Sage, not CPython.
# A successful receipt qualifies arithmetic only; it does not construct pi.

import hashlib
import json
import platform
import sys

Fp = GF({p})
P2 = ProjectiveSpace(Fp, 2, names=("X", "Y", "Z"))
X, Y, Z = P2.gens()
F = {equation}
C = Curve(F, P2)
assert C.is_smooth()
assert C.genus() == 3

P1 = C([{p1}])
P2_contact = C([{p2}])
b1 = P1.place()
b2 = P2_contact.place()
assert b1.degree() == 1 and b2.degree() == 1

# km_large requires an effective divisor of degree at least 2g+1 = 7.
D0 = 7*b1
assert D0.degree() == 7
J = C.jacobian(model="km_large", base_div=D0)
G = J.group()
zero = G.zero()
delta = G.point(b2 - b1)

# Exercise encoding, addition, negation, scalar multiplication, addflip, and
# conversion back to a divisor.  These are actual Jacobian group operations.
assert delta + zero == delta
assert delta + (-delta) == zero
assert 2*delta == delta + delta
assert delta.addflip(delta) == -(delta + delta)
assert G.point(delta.divisor()) == delta
assert 7*delta == delta + 2*delta + 4*delta

matrix_text = str(delta.defining_matrix())
receipt = {{
    "format": "nist-p224-sage-khuri-makdisi-receipt-v1",
    "status": "arithmetic backend executed",
    "curve": "P-224 accepted descended plane quartic",
    "field_prime": str(Fp.order()),
    "genus": int(C.genus()),
    "model": "km_large",
    "base_divisor": "7*P1",
    "base_divisor_degree": int(D0.degree()),
    "encoded_fixture": "[P2-P1]",
    "defining_matrix_sha256": hashlib.sha256(matrix_text.encode()).hexdigest(),
    "checks": {{
        "smooth": True,
        "zero": True,
        "negation": True,
        "addition": True,
        "scalar_multiplication": True,
        "addflip": True,
        "divisor_round_trip": True,
    }},
    "sage_version": str(SAGE_VERSION),
    "python_version": platform.python_version(),
    "scope_boundary": {{
        "qualified": "divisor encoding and Khuri-Makdisi group arithmetic on the accepted quartic",
        "not_qualified": "source point map, exceptional fibers, transpose correspondence, NIST-subgroup retraction, or timing",
    }},
}}

encoded = json.dumps(receipt, indent=2, sort_keys=True) + "\\n"
if len(sys.argv) == 2:
    with open(sys.argv[1], "w", encoding="utf-8") as handle:
        handle.write(encoded)
elif len(sys.argv) == 1:
    print(encoded, end="")
else:
    raise SystemExit("usage: sage p224_jacobian_km.sage [receipt.json]")
'''


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--curve", type=Path, default=CURVE_PATH)
    parser.add_argument("--prerequisites", type=Path, default=PREREQUISITE_PATH)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    program = build_sage_program(args.curve, args.prerequisites)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(program)
    print(args.out)


if __name__ == "__main__":
    main()
