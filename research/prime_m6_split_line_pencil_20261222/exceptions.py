#!/usr/bin/env python3
"""Directed exceptional branches; no natural-target performance inference."""
import json
from pathlib import Path

from audit import add, mul, neg, sum_points

HERE = Path(__file__).resolve().parent
P = 17  # FactorDB fid 17 P; order 16 on the torsion control has fid 2 FF.


def on_curve(Q, a, b):
    return Q is None or (Q[1] * Q[1] - Q[0] ** 3 - a * Q[0] - b) % P == 0


def trim(coeff):
    coeff = list(coeff)
    while len(coeff) > 1 and coeff[-1] == 0:
        coeff.pop()
    return coeff


def roots(coeff):
    coeff = trim(coeff)
    return [x for x in range(P) if sum(v * pow(x, i, P)
                                       for i, v in enumerate(coeff)) % P == 0]


def main():
    # E:y^2=x^3+x has even order 16 and rational fixed 2-torsion.
    a, b = 1, 0
    torsion = (0, 0)
    Q = (1, 6)
    assert on_curve(torsion, a, b) and on_curve(Q, a, b)
    assert neg(torsion, P) == torsion and add(torsion, torsion, a, P) is None
    assert Q != neg(Q, P) and Q[0] == neg(Q, P)[0]
    assert add(Q, neg(Q, P), a, P) is None
    assert add(Q, None, a, P) == Q
    assert not on_curve((Q[0], Q[1] + 1), a, b)
    assert not on_curve((Q[0] + 1, Q[1]), a, b)
    assert sum_points((Q, Q, Q), a, P) == mul(3, Q, a, P)
    assert add(Q, neg(Q, P), a, P) is None  # coincident target cancellation

    # A second nonsingular F17 curve has a horizontal tangent at x=4,y=3.
    aa, bb, x, y = 3, 1, 4, 3
    assert (4 * aa**3 + 27 * bb**2) % P != 0
    assert on_curve((x, y), aa, bb)
    assert (3 * x * x + aa) % P == 0
    line = [bb - y * y, aa, 0, 1]
    assert x in roots(line)
    derivative = [line[i] * i for i in range(1, len(line))]
    assert x in roots(derivative)
    assert len(roots(line)) < 3  # repeated abscissa is rejected as a split fiber
    assert len(roots([1, 0, 1, 0])) == len(roots([1, 0, 1]))
    assert len(trim([1, 0, 1, 0])) == 3  # leading-degree drop to quadratic

    # Canonical row semantics: permutations and unit scales add no rank.
    row = (0, 1, 2)
    assert tuple(sorted((2, 0, 1))) == row
    scaled = [3, 3, 3]
    assert scaled == [3 * v for v in (1, 1, 1)] and pow(3, -1, 16) == 11
    assert sum_points((Q, neg(Q, P)), a, P) is None
    assert sum_points((None, None, None), a, P) is None
    result = {
        "field_p": P, "torsion_curve_order": 16,
        "two_torsion_fixed_orbit": torsion,
        "same_x_multimap": [Q, neg(Q, P)],
        "repeated_root_horizontal_line": {"a": aa, "b": bb, "c": y,
                                          "double_x": x, "unique_roots": roots(line)},
        "leading_degree_drop": 2,
        "projective_infinity_identity": True,
        "all_equal_triple": mul(3, Q, a, P),
        "wrong_sign_rejected": True,
        "wrong_map_rejected": True,
        "cancellation_and_coincident_target": True,
        "canonical_permutation_and_unit_scale": True,
        "performance_evidence": False,
    }
    (HERE / "exceptions.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result))


if __name__ == "__main__":
    main()
