"""Pin sigma: enumerate the parity-preserving symplectic group (orbit of the
generators in sigma_group.py, 40320 elements) and rank every element by the
downstream Milne gap s10/s9 at the gammaiinv step of ComputeCurve.

Pipeline per candidate:
  1. permute the 36 Farkas theta constants by sigma;
  2. cheap check: every one of the 105 quartic relations has a vanishing
     sign combination (vectorised);
  3. GF(2) consistency: a simultaneous sign assignment exists (bitset solve);
  4. moduli -> 28 Aronhold-Weber bitangents -> Milne matrix N (10x18) ->
     singular value ratio s10/s9.  The correct sigma should give s10/s9 ~1e-100.

Output: candidates sorted by s10/s9, plus the best matrices.
"""
import os
import sys
import time
import itertools

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import numpy as np
import mpmath

import sigma_group as sg
import relations as rel
import curve as cv
import reconstruction as rec
import numeric as nm
import poly
from g4theta import theta_constants, TCharToIndex, acb_to_mpc, even_chars


def build_perm(sigma, chars, idx):
    """perm[i] = index of sigma(c_i) in the sorted characteristic list."""
    perm = [0] * len(chars)
    for i, c in enumerate(chars):
        cc = sum(c[k // 3][k % 3] << k for k in range(6))
        w = sg.act(sigma, cc)
        a = tuple((w >> t) & 1 for t in range(3))
        b = tuple((w >> (3 + t)) & 1 for t in range(3))
        perm[i] = idx[(a, b)]
    return perm


def main(dps=100, limit=None):
    mpmath.mp.dps = dps
    import driver as rr
    Pi = rr.load_Pi()
    Pi1 = [r[:4] for r in Pi]
    Pi2 = [r[4:] for r in Pi]
    PiJ = [Pi2[i] + Pi1[i] for i in range(4)]
    A = [r[:4] for r in PiJ]
    B = [r[4:] for r in PiJ]
    tau = nm.mul(nm.inv(A), B)
    th = theta_constants(tau, dps=dps)
    thetas = [None] + [acb_to_mpc(th[i]) for i in range(1, 257)]
    g3 = rr.farkas_g3(thetas)

    chars = sorted(even_chars(3), key=lambda c: tuple(list(c[0]) + list(c[1])))
    idx = {}
    for i, c in enumerate(chars):
        idx[(tuple(c[0]), tuple(c[1]))] = i
        idx[tuple(c[0]) + tuple(c[1])] = i
    vals = np.array([complex(g3[TCharToIndex(c)]) for c in chars])

    bs, co = rel.load_coeffs()
    cosets = np.array([[[idx[tuple(ch)] for ch in reps[j]] for j in range(3)]
                       for (b1, b2, reps) in bs])       # (105,3,4)
    coeff = np.array([c for c in co], dtype=float)        # (105,3)

    # tritangent data (fixed)
    flat = []
    for p in rec.TRITANGENTSYS:
        flat.extend(p)
    planes = rec.tritangent_planes(A, tau, flat, dps=dps)
    pairs = [(planes[2 * i], planes[2 * i + 1]) for i in range(10)]
    mats1new = [[[(a[i] * b[j] + a[j] * b[i]) / 2 for j in range(4)] for i in range(4)]
                for (a, b) in pairs]
    Xnew = [[m[i][j] for i in range(4) for j in range(i, 4)] for m in mats1new]
    vi = cv.left_kernel(Xnew)
    mons2 = [tuple(m) for m in poly.monomials_degree(3, 2)]

    gens = sg.generators()
    G = sorted(sg.orbit(gens))
    print("group elements:", len(G))
    if limit:
        G = G[:limit]

    results = []
    t0 = time.time()
    npass = 0
    for k, sigma in enumerate(G):
        perm = build_perm(sigma, chars, idx)
        v = vals[np.argsort(np.array(perm))]   # v_out[sigma(c_i)] = vals[i]
        P = np.prod(v[cosets], axis=2)                   # (105,3)
        sc = np.max(np.abs(P), axis=1)
        res = []
        for s1 in (1, -1):
            for s2 in (1, -1):
                tot = np.abs(coeff[:, 0] * P[:, 0] + coeff[:, 1] * s1 * P[:, 1]
                             + coeff[:, 2] * s2 * P[:, 2])
                res.append(tot)
        best = np.min(np.array(res), axis=0)
        if np.any(best > 1e-8 * sc):
            continue
        # GF(2) consistency
        rows = []
        for i in range(len(bs)):
            tot = [abs(coeff[i, 0] * P[i, 0] + coeff[i, 1] * s1 * P[i, 1]
                       + coeff[i, 2] * s2 * P[i, 2]) for s1 in (1, -1) for s2 in (1, -1)]
            jbest = int(np.argmin(tot))
            # order of the four combos: (1,1), (1,-1), (-1,1), (-1,-1)
            s1 = 1 if jbest in (0, 1) else -1
            s2 = 1 if jbest in (0, 2) else -1
            s = [1, s1, s2]
            for j in range(3):
                mask = 0
                for ch in cosets[i][j]:
                    mask |= 1 << int(ch)
                rows.append((mask, 0 if s[j] == 1 else 1))
        piv = {}
        ok = True
        for mask, b in rows:
            while mask:
                h = mask.bit_length() - 1
                if h in piv:
                    pm, pb = piv[h]
                    mask ^= pm
                    b ^= pb
                else:
                    piv[h] = (mask, b)
                    break
            else:
                if b:
                    ok = False
                    break
        if not ok:
            continue
        npass += 1
        # moduli + bitangents + Milne gap
        u = [mpmath.mpc(0)] * 65
        for i, c in enumerate(chars):
            u[TCharToIndex(c)] = mpmath.mpc(v[i])
        try:
            mods = cv.moduli_from_theta(u)
            bits = cv.bitangents_from_moduli(mods)
        except Exception:
            continue
        good = [i for i in range(28) if i not in (22, 23, 24)]
        bestgap = 1e9
        for sub in [good[:10], good[10:20], [9, 13, 3, 19, 16, 8, 11, 0, 4, 10],
                    [0, 1, 2, 4, 6, 7, 9, 11, 13, 16]]:
            fs = [poly.linear(bits[i]) for i in sub]
            fsq = [[poly.pmul(f, f).get(m, 0) for m in mons2] for f in fs]
            N = [[vi[k2][i] * fsq[i][j] for k2 in range(len(vi)) for j in range(6)]
                 for i in range(10)]
            M = np.array([[complex(N[i][j]) for j in range(18)] for i in range(10)])
            sv = np.linalg.svd(M, compute_uv=False)
            if abs(sv[8]) > 0:
                bestgap = min(bestgap, abs(sv[9]) / abs(sv[8]))
        results.append((bestgap, sigma))
        if k % 2000 == 0:
            print("  %d/%d  consistent=%d  elapsed %.0f s" % (k, len(G), npass, time.time() - t0))
    results.sort(key=lambda t: t[0])
    print("\ntested %d group elements, %d passed the sign-consistency test" % (len(G), npass))
    print("best Milne ratios s10/s9:")
    for r in results[:8]:
        print("   %.3e  %s" % (r[0], r[1]))
    return results


if __name__ == "__main__":
    lim = None
    if "--limit" in sys.argv:
        lim = int(sys.argv[sys.argv.index("--limit") + 1])
    main(limit=lim)
