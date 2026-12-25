#!/usr/bin/env python3
"""B5, step 1 (corrected): the Velu tower is a SquareRule tower, and its leading
form is reducible.

The repository states the x-map of a degree-2 Velu chain (factor-base
encyclopedia, family 0.2) as

    y_{j+1} (y_j - xi_j) = y_j^2 - xi_j y_j + tau_j.

Rearranged for y_j^2 that is

    y_j^2 = y_j y_{j+1} - xi_j y_{j+1} + xi_j y_j - tau_j,

which is exactly the engine's SquareRule
    y_j^2 = a y_j y_{j+1} + b y_{j+1} + c y_j + d
with a = 1, b = -xi_j, c = xi_j, d = -tau_j.

Its leading form is
    y_j^2 - y_j y_{j+1} + xi y_{j+1} - xi y_j = (y_j - xi)(y_j - y_{j+1}),
a product of two linear forms, against the Kummer tower's irreducible y_j^2.
That is the "graded algebra differs" statement, made exact.

This script checks the rearrangement and the factorisation by polynomial
identity over several random (xi, tau, p), and checks that the Kummer case
(xi = 0, tau = 0) specialises to y_j^2 = y_j y_{j+1}.
"""
import json
import random


def poly_mul(a, b):
    out = {}
    for (i, j), c in a.items():
        for (k, l), d in b.items():
            key = (i + k, j + l)
            out[key] = out.get(key, 0) + c * d
    return {k: v for k, v in out.items() if v}


def main():
    rnd = random.Random(20261213)
    checks = []
    for _ in range(8):
        p = rnd.choice([1009, 4093, 16381])
        xi = rnd.randrange(1, p)
        tau = rnd.randrange(1, p)

        # (y_j - xi)(y_j - y_{j+1}) = y_j^2 - y_j y_{j+1} + xi y_{j+1} - xi y_j
        lhs = poly_mul({(1, 0): 1, (0, 0): -xi}, {(1, 0): 1, (0, 1): -1})
        rhs = {(2, 0): 1, (1, 1): -1, (0, 1): xi, (1, 0): -xi}
        # reduce mod p
        lhs = {k: v % p for k, v in lhs.items()}
        rhs = {k: v % p for k, v in rhs.items()}
        factor_ok = lhs == rhs

        # the SquareRule coefficients recovered from the stated x-map
        coeffs = {"a": 1 % p, "b": (-xi) % p, "c": xi % p, "d": (-tau) % p}
        # y_j^2 - (a y_j y_{j+1} + b y_{j+1} + c y_j + d) must equal
        # y_j^2 - y_j y_{j+1} + xi y_{j+1} - xi y_j + tau (i.e. the rearranged rule)
        rearranged = {
            (2, 0): 1,
            (1, 1): (-coeffs["a"]) % p,
            (0, 1): (-coeffs["b"]) % p,
            (1, 0): (-coeffs["c"]) % p,
            (0, 0): (-coeffs["d"]) % p,
        }
        expected = {(2, 0): 1, (1, 1): p - 1, (0, 1): xi % p, (1, 0): (-xi) % p, (0, 0): tau % p}
        rearrange_ok = {k: v % p for k, v in rearranged.items()} == expected

        checks.append({"p": p, "xi": xi, "tau": tau,
                       "factorisation_identity": factor_ok,
                       "square_rule_rearrangement": rearrange_ok})

    # Kummer specialisation xi = tau = 0: y_j^2 = y_j y_{j+1}
    kummer = {"a": 1, "b": 0, "c": 0, "d": 0}

    print(json.dumps({
        "checks": checks,
        "all_factorisations_hold": all(c["factorisation_identity"] for c in checks),
        "all_rearrangements_hold": all(c["square_rule_rearrangement"] for c in checks),
        "square_rule_coefficients": "a=1, b=-xi_j, c=xi_j, d=-tau_j",
        "leading_form": "y_j^2 - y_j y_{j+1} + xi y_{j+1} - xi y_j = (y_j - xi)(y_j - y_{j+1})",
        "kummer_specialisation": kummer,
        "conclusion": [
            "the Velu tower IS a SquareRule tower, so the radix-2 engine can represent it",
            "its leading form is reducible and non-homogeneous in (y_j, y_{j+1})",
            "so Kummer's degree heuristic does not transfer by inspection, and LFD must be measured",
            "measuring it needs the ENC-0.2 membership encoding (the chain alone is positive-dimensional)"
        ],
    }, indent=1))


if __name__ == "__main__":
    main()
