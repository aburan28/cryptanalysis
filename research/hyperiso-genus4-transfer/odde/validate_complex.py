#!/usr/bin/env python3
"""validate_complex.py -- end-to-end validation of the (3,3)-isogeny theta step over C.

Domain: the explicit genus-2 curve  C: y^2 = x^6 + 3x + 1.  Its period matrix tau
is computed independently by Sage (Riemann surface + homology basis, prec 150;
see get_tau.sage).  Everything else is computed from tau by theta series.

Certificates
  (1) the level-n theta null point satisfies ALL quartic Riemann relations
      (Koizumi eq. (3) at z = 0, every i,j,k,l,m and every character);
  (2) the (3,3)-step with kernel (1/3)Z^2/Z^2 reproduces exactly the level-n theta
      null point of the ANALYTIC quotient B = C^2/(3 tau Z^2 + Z^2)
      (theta constants at 3 tau straight from the series: no isogeny formula used);
  (3) the codomain null point satisfies all Riemann relations;
  (4) invariance of the output under arbitrary rescaling of the three kernel
      vectors (this exercises the lambda^ell / alpha bookkeeping of Alg. 4.3);
  (5) independence of the choice of the matrix F (F^t F = 3 I, r = 4);
  (6) two composed steps give the 9-isogeny: theta(0, 9 tau).

n = 2 and n = 4 are both validated (level 4 is the level used by the genus-4 code).
"""

import json
import math
import random

from thetacore import Idx, ComplexField, theta_series, chi_sign, t2_indices
from cr_step import cr_isogeny, paper_F, default_F


def load_tau(fn):
    d = json.load(open(fn))
    return [[complex(e.replace("*I", "j").replace("I", "j").replace(" ", ""))
             for e in row] for row in d["tau"]]


def exhaustive_riemann(null, n, F):
    """All instances of the level-n quartic Riemann relations; returns
    (tested, degenerate, worst relative deviation)."""
    g = int(round(math.log(len(null), n)))
    I = Idx(n, g)
    tvals = t2_indices(n, g)
    tmasks = list(Idx(2, g).all())
    scale = max(abs(x) for x in null) ** 4
    worst, tested, degenerate = 0.0, 0, 0

    def quad(i, j, chi):
        s = 0
        for tm, t in zip(tmasks, tvals):
            s += chi_sign(chi, tm) * null[I.add(i, t)] * null[I.add(j, t)]
        return s

    for i in I.all():
        for j in I.all():
            for k in I.all():
                for m in I.all():
                    l = I.sub(I.sub(I.sub(I.add(m, m), i), j), k)
                    ip, jp, kp, lp = I.sub(m, i), I.sub(m, j), I.sub(m, k), I.sub(m, l)
                    for chi in range(2 ** g):
                        lhs = quad(i, j, chi) * quad(k, l, chi)
                        rhs = quad(ip, jp, chi) * quad(kp, lp, chi)
                        den = max(abs(lhs), abs(rhs))
                        if den < 1e-9 * scale:
                            degenerate += 1
                            continue
                        tested += 1
                        worst = max(worst, abs(lhs - rhs) / den)
    return tested, degenerate, worst


def norm(v):
    m = max(abs(x) for x in v)
    i0 = next(i for i, x in enumerate(v) if abs(x) > 1e-10 * m)
    return [x / v[i0] for x in v]


def maxdev(a, b):
    a, b = norm(a), norm(b)
    return max(abs(x - y) for x, y in zip(a, b))


def run(n, tau, F):
    print("\n" + "=" * 78)
    print("LEVEL n = %d" % n)
    print("=" * 78)
    q = theta_series(tau, n, [0, 0], N=14)
    lifts = {(1, 0): theta_series(tau, n, [1.0 / 3, 0.0], N=14),
             (0, 1): theta_series(tau, n, [0.0, 1.0 / 3], N=14),
             (1, 1): theta_series(tau, n, [1.0 / 3, 1.0 / 3], N=14)}
    tauB = [[3 * tau[i][j] for j in range(2)] for i in range(2)]
    qB = theta_series(tauB, n, [0, 0], N=14)

    print("[1] domain theta null point (%d values), Riemann relations:" % len(q))
    t, dg, w = exhaustive_riemann(q, n, F)
    print("    exhaustive: %d tested, %d degenerate, worst rel dev %.2e" % (t, dg, w))

    print("[2] (3,3)-step, kernel (1/3)Z^2/Z^2 with exact affine lifts (lambda_i = 1):")
    res = cr_isogeny(q, lifts, n, paper_F(), 3, F)
    print("    alpha_i = lambda_i^3 =", ["%.12f" % abs(v) for v in res["alpha"].values()],
          " monomial exponents divisible by 3:", res["bad_expo"] == 0)
    print("    output vs theta constants at 3*tau (independent analytic quotient): %.2e"
          % maxdev(res["null"], qB))

    print("[3] codomain Riemann relations:")
    t2, dg2, w2 = exhaustive_riemann(res["null"], n, F)
    print("    exhaustive: %d tested, %d degenerate, worst rel dev %.2e" % (t2, dg2, w2))

    print("[4] invariance under rescaling of the kernel vectors (alpha != 1 here):")
    rnd = random.Random(11)
    ref = res["null"]
    ref_un = cr_isogeny(q, lifts, n, paper_F(), 3, F, normalize=False)["null"]
    for trial in range(3):
        sc = [complex(rnd.uniform(0.3, 2.0), rnd.uniform(-1, 1)) for _ in range(3)]
        l2 = {(1, 0): [sc[0] * z for z in lifts[(1, 0)]],
              (0, 1): [sc[1] * z for z in lifts[(0, 1)]],
              (1, 1): [sc[2] * z for z in lifts[(1, 1)]]}
        r2 = cr_isogeny(q, l2, n, paper_F(), 3, F, normalize=False)
        print("    rescaling %d: alpha=%s  max dev vs reference %.2e"
              % (trial, ["%.6f" % abs(v) for v in r2["alpha"].values()],
                 maxdev(r2["null"], ref_un)))

    print("[5] independence of the matrix F:")
    r3 = cr_isogeny(q, lifts, n, default_F(), 3, F)
    print("    max dev paper_F vs default_F: %.2e" % maxdev(r3["null"], ref))

    print("[6] two composed steps = the 9-isogeny (period 9*tau):")
    nlifts = {(1, 0): theta_series(tauB, n, [1.0 / 3, 0.0], N=14),
              (0, 1): theta_series(tauB, n, [0.0, 1.0 / 3], N=14),
              (1, 1): theta_series(tauB, n, [1.0 / 3, 1.0 / 3], N=14)}
    res2 = cr_isogeny(res["null"], nlifts, n, paper_F(), 3, F)
    tau9 = [[9 * tau[i][j] for j in range(2)] for i in range(2)]
    q9 = theta_series(tau9, n, [0, 0], N=14)
    print("    step(step(theta(0,tau))) vs theta(0,9 tau): %.2e" % maxdev(res2["null"], q9))
    return dict(r1=(t, dg, w), step=maxdev(res["null"], qB), r2=(t2, dg2, w2))


def main():
    F = ComplexField()
    tau = load_tau("tau_generic.json")
    print("=" * 78)
    print("(3,3)-isogeny theta step over C, genus 2")
    print("curve C: y^2 = x^6 + 3x + 1; tau from Sage's Riemann surface (prec 150)")
    print("=" * 78)
    print("tau =", [["%.6f%+.6fj" % (z.real, z.imag) for z in row] for row in tau])
    out = {}
    for n in (2, 4):
        out[n] = run(n, tau, F)
    print("\n" + "=" * 78)
    print("SUMMARY")
    for n in (2, 4):
        print("  n=%d: Riemann(domain) %d tested/%.1e, step vs analytic quotient %.1e,"
              " Riemann(codomain) %d tested/%.1e"
              % (n, out[n]["r1"][0], out[n]["r1"][2], out[n]["step"],
                 out[n]["r2"][0], out[n]["r2"][2]))
    print("=" * 78)


if __name__ == "__main__":
    main()
