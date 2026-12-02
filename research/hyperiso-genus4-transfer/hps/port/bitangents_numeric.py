"""Find all 28 bitangents of the reconstructed plane quartic numerically.

A line l = (l0,l1,l2) is a bitangent iff the restricted binary quartic is a
perfect square (a x^2 + b x + c)^2, which is equivalent to the two polynomial
conditions

    E1 = c3^2 c0 - c1^2 c4 = 0,
    E2 = (c2 - c3^2/(4 c4))^2 - 4 c4 c0 = 0

(on a chart where c4 != 0).  We solve {E1, E2} = 0 in P^2 by Newton from many
random starts and match the solutions with the 25 known (tangent) bitangents
from the Aronhold-Weber formulas; the remaining ones are the block-(6) family
(alpha_67, alpha_57, alpha_56).
"""
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import numpy as np
import mpmath

import curve as cv
import poly


def restrict_np(Fd, b):
    idx = int(np.argmax(np.abs(b)))
    oth = [i for i in range(3) if i != idx]
    P = np.zeros(3, complex)
    Q = np.zeros(3, complex)
    P[oth[0]] = 1
    P[idx] = -b[oth[0]] / b[idx]
    Q[oth[1]] = 1
    Q[idx] = -b[oth[1]] / b[idx]
    coeff = np.zeros(5, complex)
    for m, c in Fd.items():
        p1 = np.array([1.0 + 0j])
        for i in range(3):
            for _ in range(m[i]):
                np2 = np.zeros(len(p1) + 1, complex)
                np2[:-1] += p1 * P[i]
                np2[1:] += p1 * Q[i]
                p1 = np2
        coeff[:len(p1)] += c * p1
    return coeff


def conditions(Fd, x):
    """x = (a,b) with line (a,b,1). Returns (E1, E2)."""
    c4, c3, c2, c1, c0 = restrict_np(Fd, np.array([x[0], x[1], 1.0 + 0j]))
    E1 = c3 * c3 * c0 - c1 * c1 * c4
    E2 = (c2 - c3 * c3 / (4 * c4)) ** 2 - 4 * c4 * c0
    return np.array([E1, E2])


def solve_bitangents(mods, nstarts=300, seed=0):
    Fq, u0, u1, u2 = cv.riemann_model_from_moduli(mods)
    Fd = {m: complex(c) for m, c in Fq.items()}
    rng = np.random.default_rng(int(seed))
    sols = []
    for t in range(nstarts):
        x = rng.normal(size=2) * 2 + 1j * rng.normal(size=2) * 2
        ok = False
        for it in range(80):
            f = conditions(Fd, x)
            # numerical Jacobian
            J = np.zeros((2, 2), complex)
            h = 1e-7
            for k in range(2):
                xp = x.copy(); xp[k] += h
                xm = x.copy(); xm[k] -= h
                J[:, k] = (conditions(Fd, xp) - conditions(Fd, xm)) / (2 * h)
            try:
                dx = np.linalg.lstsq(J, -f, rcond=None)[0]
            except Exception:
                break
            x = x + dx
            if np.linalg.norm(dx) < 1e-13:
                ok = True
                break
        if not ok:
            continue
        if np.linalg.norm(conditions(Fd, x)) > 1e-8:
            continue
        b = np.array([x[0], x[1], 1.0 + 0j])
        if not np.all(np.isfinite(b)):
            continue
        # filter: the restricted quartic must have two double roots
        c4, c3, c2, c1, c0 = restrict_np(Fd, b)
        if abs(c4) < 1e-12 * max(abs(c4), abs(c3), abs(c2), abs(c1), abs(c0)):
            continue
        roots = np.roots([c4, c3, c2, c1, c0])
        if len(roots) != 4:
            continue
        d = min(abs(roots[0]-roots[1]) + abs(roots[2]-roots[3]),
                abs(roots[0]-roots[2]) + abs(roots[1]-roots[3]),
                abs(roots[0]-roots[3]) + abs(roots[1]-roots[2]))
        if d > 1e-6:
            continue
        b = b / np.linalg.norm(b)
        new = True
        for s in sols:
            # projective: compare up to a complex phase
            if abs(np.vdot(b, s)) / (np.linalg.norm(b) * np.linalg.norm(s)) > 1 - 1e-10:
                new = False
                break
        if new:
            sols.append(b)
    return sols, Fq


def main():
    mpmath.mp.dps = 60
    import driver as rr
    from g4theta import theta_constants, TCharToIndex, acb_to_mpc, even_chars
    import numeric as nm
    Pi = rr.load_Pi()
    Pi1 = [r[:4] for r in Pi]
    Pi2 = [r[4:] for r in Pi]
    PiJ = [Pi2[i] + Pi1[i] for i in range(4)]
    A = [r[:4] for r in PiJ]
    B = [r[4:] for r in PiJ]
    tau = nm.mul(nm.inv(A), B)
    th = theta_constants(tau, dps=60)
    thetas = [None] + [acb_to_mpc(th[i]) for i in range(1, 257)]
    g3 = rr.farkas_g3(thetas)
    mods = cv.moduli_from_theta(g3)
    t0 = time.time()
    sols, Fq = solve_bitangents(mods, nstarts=400)
    print("distinct solutions found:", len(sols), " in %.1f s" % (time.time() - t0))
    bits = cv.bitangents_from_moduli(mods)
    known = [np.array([complex(x) for x in b]) for i, b in enumerate(bits) if i not in (22, 23, 24)]
    known = [b / np.linalg.norm(b) for b in known]
    matched = 0
    new = []
    for s in sols:
        if any(abs(np.vdot(s, k)) / (np.linalg.norm(s) * np.linalg.norm(k)) > 1 - 1e-6 for k in known):
            matched += 1
        else:
            new.append(s)
    print("matched with the 25 Aronhold-Weber bitangents:", matched)
    print("new solutions (should be the block-(6) family):", len(new))
    for s in new:
        print("   ", [complex(round(x.real, 6), round(x.imag, 6)) for x in s])
    return new


if __name__ == "__main__":
    main()
