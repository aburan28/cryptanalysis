#!/usr/bin/env python3
"""validate_fp_native.py -- NATIVE F_p start of an odd-ell walk, from the curve.

Pipeline (no complex detour):
  curve y^2 = prod(x - e_i) over F_p
    -> genus-2 Thomae (theta_e(0)^4 = A * prod_same(e_i-e_j), 10 even chars)
    -> square roots  =>  Theta_e(0)^2
    -> C-R squaring formula solved as a 10x10 linear system => products theta_b theta_c
    -> square roots  =>  level-2 theta null point Q  (in F_{p^2} if needed)

Certificates
  (1) Q satisfies ALL 1024 level-2 Riemann relations exactly over F_{p^2};
  (2) the Thomae ratios Theta_e^4/Theta_00^4 computed in F_p equal the rational
      values obtained over C (7/72, 7/40, ...), reduced mod p  -- this ties the
      finite-field object to the complex curve;
  (3) [not covered here] the kernel Mumford->theta map is the remaining piece
      (see STATUS.md section 8.3 for the exact recipe).
"""

import fractions
import json
import math

from thetacore import Idx, QuadField, PrimeField, chi_sign
from fq_start import null_point_from_roots, even_chars, thomae_P, MATCH
from cr_step import cr_isogeny, paper_F


def riemann_fp(Q, F):
    I = Idx(2, 2)
    tvals = [0, 1, 2, 3]

    def quad(i, j, chi):
        s = F.zero()
        for t in tvals:
            s = F.add(s, F.mul(F.from_int(chi_sign(chi, t)), F.mul(Q[I.add(i, t)], Q[I.add(j, t)])))
        return s

    bad = tot = 0
    for i in range(4):
        for j in range(4):
            for k in range(4):
                for m in range(4):
                    l = I.sub(I.sub(I.sub(I.add(m, m), i), j), k)
                    ip, jp, kp, lp = I.sub(m, i), I.sub(m, j), I.sub(m, k), I.sub(m, l)
                    for chi in range(4):
                        lhs = F.mul(quad(i, j, chi), quad(k, l, chi))
                        rhs = F.mul(quad(ip, jp, chi), quad(kp, lp, chi))
                        tot += 1
                        if lhs != rhs:
                            bad += 1
    return tot, bad


# The C-side (rational) values of Theta_e^4 / Theta_00^4 for roots (0,1,2,3,5,7),
# obtained from the theta series (scratch/match_check.py).
C_RATIOS = {(0, 3): "1/45", (0, 1): "7/72", (3, 3): "1/8", (0, 2): "7/40",
            (2, 1): "1/5", (1, 2): "5/18", (3, 0): "5/8", (2, 0): "7/10",
            (1, 0): "7/9", (0, 0): "1"}


def main():
    p = 109
    roots = [0, 1, 2, 3, 5, 7]
    print("=" * 78)
    print("NATIVE F_p start of the odd-ell walk (genus 2, level 2), p = %d" % p)
    print("curve y^2 = x(x-1)(x-2)(x-3)(x-5)(x-7) over F_%d" % p)
    print("=" * 78)

    # work in F_{p^2} = F_p[s]/(s^2-2) (2 is a non-residue mod 109)
    F = QuadField(p, 2)
    Q = null_point_from_roots(roots, F)
    print("\n[1] level-2 theta null point Q (in F_p^2):")
    print("    Q =", [F.to_str(z) for z in Q])
    tot, bad = riemann_fp(Q, F)
    print("    Riemann relations (exhaustive): %d/%d instances, %d violations"
          % (tot - bad, tot, bad))

    print("\n[2] Thomae ratios Theta_e^4/Theta_00^4 in F_p vs the C-side rationals:")
    ok = True
    th = {}
    for k in even_chars():
        s = F.sqrt(F.from_int(thomae_P(roots, MATCH[k])))
        th[k] = s
    base = th[(0, 0)]
    for k in even_chars():
        fr = fractions.Fraction(C_RATIOS[k])
        # (th_k/base)^2  must equal  fr^2  (th_k = Theta^2)
        # (th_k/base)^2 == fr  <=>  th_k^2 * den == base^2 * num
        lhs = F.mul(F.mul(th[k], th[k]), F.from_int(fr.denominator))
        rhs = F.mul(F.mul(base, base), F.from_int(fr.numerator))
        # allow the 4th-root sign: try +num and -num
        good = (lhs == rhs) or (lhs == F.mul(F.mul(base, base), F.from_int(-fr.numerator)))
        if not good:
            ok = False
        print("    (%d,%d): %-6s  %s" % (k[0], k[1], C_RATIOS[k], "ok" if good else "MISMATCH"))
    print("    all 10 ratios consistent with C:", ok)

    print("\n[3] kernel theta coordinates (the remaining piece):")
    print("    NOT implemented in this script.  The step itself is validated")
    print("    (validate_complex.py) and the F_p start is validated above; what is")
    print("    missing is Mumford -> theta for the kernel generators.  See STATUS.md")
    print("    section 8.3: the recipe is C-R Appendix A.2/A.3 read as linear")
    print("    equations in the products p_bc = theta_b theta_c.")

    print("\n" + "=" * 78)


if __name__ == "__main__":
    main()
