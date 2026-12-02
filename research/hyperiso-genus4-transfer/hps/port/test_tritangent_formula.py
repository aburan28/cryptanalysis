"""Test of Magma's Jacobi-derivative-formula route (ComputeTritangents).

For an odd characteristic chi and each position k = 1..4, Magma builds the
fundamental system
    tritangentbasis[1..k-1] + [chi] + tritangentbasis[k+1..4]
calls special_fundamental_system, multiplies the theta constants over S1 and S2
and forms (s1*T1 + s2*T2)/constant[k], where constant[k] is the same expression
for the 5th basis characteristic.

Here we compute T1, T2 (no signs needed) and check whether one of the four
combinations (T1 +- T2)/constant[k] is proportional to the exact derivative
vector  (d/dz theta_chi)(0) * Pi1^{-1}  computed with FLINT.  This validates
the S1/S2 part of the azygetic machinery without needing
signs_in_derivative_formula.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import mpmath
import numeric as nm
import azygetic as az
import driver as rr
from g4theta import theta_constants, theta_jets, TCharToIndex, acb_to_mpc


TRITANGENTBASIS = [
    [1, 1, 1, 0, 1, 1, 1, 0],
    [1, 0, 1, 0, 0, 0, 1, 0],
    [1, 1, 1, 0, 0, 0, 1, 0],
    [1, 0, 1, 0, 0, 1, 1, 0],
    [0, 1, 1, 0, 0, 1, 0, 0],
]


def theta_val(thetas, v):
    return thetas[TCharToIndex([v[:4], v[4:]])]


def product_over(thetas, S):
    p = mpmath.mpc(1)
    for v in S:
        p *= theta_val(thetas, v)
    return p


def main(dps=120):
    mpmath.mp.dps = dps
    Pi = rr.load_Pi()
    Pi1 = [r[:4] for r in Pi]
    Pi2 = [r[4:] for r in Pi]
    PiJ = [Pi2[i] + Pi1[i] for i in range(4)]
    A = [r[:4] for r in PiJ]
    B = [r[4:] for r in PiJ]
    tau = nm.mul(nm.inv(A), B)
    th = theta_constants(tau, dps=dps)
    thetas = [None] + [acb_to_mpc(th[i]) for i in range(1, 257)]
    jets = theta_jets(tau, [0] * 4, ord=1, dps=dps)
    Pi1inv = nm.inv(nm.mat(A))

    def deriv_plane(v):
        j = jets[TCharToIndex([v[:4], v[4:]])]
        d = [acb_to_mpc(x) for x in j[1:5]]
        return [sum(d[k] * Pi1inv[k][l] for k in range(4)) for l in range(4)]

    # the constant[k] normalisation (from the 5th basis characteristic)
    constant = []
    for k in range(4):
        temp = TRITANGENTBASIS[:k] + [TRITANGENTBASIS[4]] + TRITANGENTBASIS[k + 1:4]
        S1, S2, S = az.special_fundamental_system(temp)
        constant.append((product_over(thetas, S1), product_over(thetas, S2)))
    print("constant (T1,T2) magnitudes:",
          [(mpmath.nstr(abs(a), 4), mpmath.nstr(abs(b), 4)) for (a, b) in constant])

    # basis of 4 tritangent planes (derivative vectors of the first 4 basis chars)
    Bmat = [deriv_plane(v) for v in TRITANGENTBASIS[:4]]
    Binv = nm.inv(nm.mat(Bmat))

    def basis_coords(v):
        return [sum(v[i] * Binv[i][j] for i in range(4)) for j in range(4)]

    worst = {}
    for pairidx, pair in enumerate(rr.__dict__.get("_", None) or []):
        pass
    from reconstruction import TRITANGENTSYS
    for i, (c1, c2) in enumerate(TRITANGENTSYS):
        for j, chi in enumerate([c1, c2]):
            T = []
            for k in range(4):
                temp = TRITANGENTBASIS[:k] + [chi] + TRITANGENTBASIS[k + 1:4]
                S1, S2, S = az.special_fundamental_system(temp)
                T.append((product_over(thetas, S1), product_over(thetas, S2)))
            der = basis_coords(deriv_plane(chi))
            # try the four sign combinations and see which reproduces der
            best = None
            for s1 in (1, -1):
                for s2 in (1, -1):
                    vec = [(s1 * T[k][0] + s2 * T[k][1]) / (s1 * constant[k][0] + s2 * constant[k][1])
                           for k in range(4)]
                    # proportionality with der
                    ratios = [vec[k] / der[k] for k in range(4) if abs(der[k]) > 0]
                    spread = max(abs(r - ratios[0]) for r in ratios) / abs(ratios[0])
                    if best is None or spread < best[0]:
                        best = (spread, s1, s2)
            key = (i, j)
            worst[key] = best
    spreads = sorted(v[0] for v in worst.values())
    print("proportionality spread over the 20 planes (sorted, float):")
    print("  min %.2e  median %.2e  max %.2e" % (float(spreads[0]), float(spreads[10]), float(spreads[-1])))


if __name__ == "__main__":
    main()
