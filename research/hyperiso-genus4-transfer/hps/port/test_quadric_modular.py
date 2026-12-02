"""Tritangent planes from theta derivatives on the modular example.

Checks:
  * the 20 planes come from the 10 hard-coded pairs of odd characteristics;
  * the 10x10 matrix Xnew of upper-triangular parts has rank 7, kernel dim 3
    (this is what ComputeCurve's `Nrows(vi)` requires);
  * the three kernel quadrics are smooth (rank 4).

Run: sage test_quadric_modular.py
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import mpmath
import numeric as nm
import reconstruction as rec

DPS = 120


def load_Pi():
    rows = []
    with open(os.path.join(HERE, "..", "data", "modular_Pi.txt")) as f:
        vals = [line.split() for line in f if line.strip()]
    for k in range(4):
        rows.append([mpmath.mpc(mpmath.mpf(vals[k * 8 + j][0]),
                                mpmath.mpf(vals[k * 8 + j][1])) for j in range(8)])
    return rows


def main():
    mpmath.mp.dps = DPS
    Pi = load_Pi()
    Pi1 = [row[:4] for row in Pi]
    Pi2 = [row[4:] for row in Pi]
    PiJ = [Pi2[i] + Pi1[i] for i in range(4)]      # HPS: HorizontalJoin(Pi2, Pi1)
    A = [row[:4] for row in PiJ]
    B = [row[4:] for row in PiJ]
    tau = nm.mul(nm.inv(A), B)
    planes_flat = []
    for pair in rec.TRITANGENTSYS:
        planes_flat.extend(pair)
    planes = rec.tritangent_planes(A, tau, planes_flat, dps=DPS)
    pairs = [(planes[2 * i], planes[2 * i + 1]) for i in range(10)]
    mats = []
    for (a, b) in pairs:
        mats.append([[(a[i] * b[j] + a[j] * b[i]) / 2 for j in range(4)] for i in range(4)])
    X = [[m[i][j] for i in range(4) for j in range(i, 4)] for m in mats]
    ker = nm.kernel(nm.mat(X))
    print("Xnew rank:", nm.rank(nm.mat(X)), " kernel dim:", len(ker))
    assert len(ker) == 3, "expected kernel dimension 3 (as in ComputeCurve)"
    for t, v in enumerate(ker):
        Q = [[sum(v[i] * mats[i][r][s] for i in range(10)) for s in range(4)] for r in range(4)]
        print("  kernel quadric %d: determinant %s, rank %d"
              % (t, mpmath.nstr(mpmath.det(mpmath.matrix(Q)), 8), nm.rank(Q)))
        assert nm.rank(Q) == 4
    print("OK")


if __name__ == "__main__":
    main()
