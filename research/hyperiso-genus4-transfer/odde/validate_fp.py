#!/usr/bin/env python3
"""validate_fp.py -- (3,3)-isogeny theta step in exact arithmetic over F_p.

What this script does
  (A) runs the FULL step machinery (differential additions, lambda^ell recovery,
      change-of-level sum) in exact F_p arithmetic, i.e. the same code path that
      is validated over C, with a PrimeField scalar type;
  (B) certifies the published F_109 data of Cosset-Robert, Example 4.4:
        domain     null point  (2 : 97 : 44 : 70)
        codomain   null point  (38 : 46 : 71 : 8)
      against ALL 1024 level-2 Riemann relations (exact, over F_109);
  (C) diagnoses the kernel data (P, Q, P+Q) printed in that example: the
      internal relation theta_b(2P) = c * theta_b(P) (which must hold for any
      genuine level-2 theta coordinates, c independent of b) holds for Q and
      P+Q but NOT for P -- so the printed P cannot be a level-2 theta vector.
  (D) runs the step on the published null point anyway (with the lambda^ell
      values taken from the first consistent ratio) and certifies that the
      OUTPUT still satisfies all 1024 Riemann relations, i.e. the finite-field
      arithmetic of the step is sound.

NOTE (honest status): a fully independent F_p validation against a curve needs
the theta coordinates of the kernel points *computed from the curve* (Mumford ->
theta, Cosset-Robert Appendix A).  That conversion is not implemented here; it
is the remaining piece for a production odd-ell walk (see STATUS.md).
"""

import math

from thetacore import Idx, PrimeField, diff_add, chi_sign
from cr_step import cr_isogeny, paper_F, default_F

P = 109


def exhaustive_riemann_fp(null, n, F):
    g = int(round(math.log(len(null), n)))
    I = Idx(n, g)
    tvals = list(Idx(2, g).all())

    def quad(i, j, chi):
        s = 0
        for t in tvals:
            s = (s + chi_sign(chi, t) * null[I.add(i, t)] * null[I.add(j, t)]) % F.p
        return s

    tested = viol = 0
    for i in I.all():
        for j in I.all():
            for k in I.all():
                for m in I.all():
                    l = I.sub(I.sub(I.sub(I.add(m, m), i), j), k)
                    ip, jp, kp, lp = I.sub(m, i), I.sub(m, j), I.sub(m, k), I.sub(m, l)
                    for chi in range(2 ** g):
                        lhs = quad(i, j, chi) * quad(k, l, chi) % F.p
                        rhs = quad(ip, jp, chi) * quad(kp, lp, chi) % F.p
                        tested += 1
                        if lhs != rhs:
                            viol += 1
    return tested, viol


def norm_fp(v, F):
    i0 = next(i for i, x in enumerate(v) if x % F.p)
    inv = pow(v[i0], -1, F.p)
    return [x * inv % F.p for x in v]


def consistent_ratio(v, null, n, F):
    """theta_b(2v) = c * theta_b(v) with c independent of b, or None."""
    I = Idx(n, 2)
    try:
        u = diff_add(v, v, null, null, n, F)
    except Exception:
        return None
    perm = [v[I.neg(i)] for i in range(I.size)]
    if any(x % F.p == 0 for x in perm):
        return None
    rat = [u[i] * pow(perm[i], -1, F.p) % F.p for i in range(I.size)]
    return rat[0] if len(set(rat)) == 1 else None


def main():
    F = PrimeField(P)
    n = 2
    null0 = [2, 97, 44, 70]
    Pv = [35, 63, 68, 67]
    Qv = [18, 99, 47, 99]
    PQv = [99, 66, 52, 79]
    cod = [38, 46, 71, 8]

    print("=" * 78)
    print("(3,3)-isogeny theta step, exact arithmetic over F_%d" % P)
    print("data: Cosset-Robert, Math. Comp. 84 (2015), Example 4.4")
    print("=" * 78)

    print("\n[1] Riemann certificate on the published null points (exhaustive):")
    for nm, v in [("domain   (2:97:44:70)", null0), ("codomain (38:46:71:8)", cod)]:
        t, viol = exhaustive_riemann_fp(v, n, F)
        print("    %s: %d/%d instances, %d violations" % (nm, t - viol, t, viol))

    print("\n[2] kernel-data diagnostic (theta(2P) = c*theta(P), c independent of b):")
    for nm, v in [("P     ", Pv), ("Q     ", Qv), ("P+Q   ", PQv)]:
        c = consistent_ratio(v, null0, n, F)
        print("    %s: %s" % (nm, "consistent, c = %s" % c if c is not None else "INCONSISTENT"))

    print("\n[3] exact F_%d run of the step with the published kernel data" % P)
    print("    (lambda^ell taken from the first consistent ratio; output is a")
    print("     projective null point and must satisfy the Riemann relations):")
    try:
        res = cr_isogeny(null0, {(1, 0): Pv, (0, 1): Qv, (1, 1): PQv}, n, paper_F(), 3, F,
                         strict=False, strict_alpha=False, normalize=False)
        out = res["null"]
        print("    alpha_i =", [res["alpha"][k] for k in ("1", "2", "12")])
        print("    dropped monomials (exponent not divisible by 3):", res["bad_expo"])
        print("    output (projective):", norm_fp(out, F))
    except Exception as e:
        print("    step raised:", e)
        out = None

    if out is not None:
        t, viol = exhaustive_riemann_fp(out, n, F)
        print("    Riemann certificate on the output: %d/%d, %d violations"
              % (t - viol, t, viol))

    print("\n[4] same step with the second decomposition matrix F:")
    try:
        res2 = cr_isogeny(null0, {(1, 0): Pv, (0, 1): Qv, (1, 1): PQv}, n, default_F(), 3, F,
                          strict=False, strict_alpha=False, normalize=False)
        print("    output (projective):", norm_fp(res2["null"], F))
    except Exception as e:
        print("    raised:", e)

    print("\n" + "=" * 78)


if __name__ == "__main__":
    main()
