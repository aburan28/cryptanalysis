"""T1: systematic search for the domain->codomain level-(2,2) relation (standard kernel,
tau -> tau/2), genus 4.

Phase A: exact-form test of the duplication/Landen relation
    V'[al,bpr]^2 = sum_eps (-1)^{bpr.(al^eps)} a_eps a_{al^eps}
   on 3 random symmetric tau, all 256 (al,bpr), NO free scalar (coefficient exactly 1),
   plus failing controls.

Phase B: UNBIASED scan. For representative targets (al,bpr), fit the general
   shifted-autocorrelation model  V'^2 = sum_eps c_eps a_eps a_{eps^s}
   for every shift s in (Z/2)^4 (16 complex unknowns, 24 tau, least squares) and
   see which shift wins; then compare the fitted coefficients to the closed form.
"""
import numpy as np, itertools
from theta_core import (popc, sample_tau, theta_first, theta22, lvl4_null,
                        dup_pred, a_from_Q, Qp_from_Vp, c_bits, z4_code)

def rel(x, y):
    """is y = c*x entrywise for one scalar c? max relative deviation from best c."""
    m = np.abs(x) > 1e-8 * np.max(np.abs(x))
    c = (y[m] @ x.conjugate()[m]) / (x[m] @ x.conjugate()[m])
    return np.max(np.abs(y[m] - c * x[m])) / np.max(np.abs(y[m]))

def dev0(pred, direct):
    """relative deviation of pred vs direct, no free scalar, on significant entries."""
    m = np.abs(direct) > 1e-8 * np.max(np.abs(direct))
    return np.max(np.abs(pred[m] - direct[m])) / np.max(np.abs(direct))

print("=" * 78)
print("PHASE A: exact-form test of the duplication relation, 3 random symmetric tau")
print("=" * 78)
worst = 0.0
for seed in (201, 202, 203):
    tau = sample_tau(seed)
    a = theta_first(tau, 4, N=5)
    Vp = theta22(tau / 2, 4, N=8)              # codomain level-(2,2) at tau/2 (mod-2 reps)
    pred = dup_pred(a, 4)
    d = dev0(pred, Vp ** 2)
    worst = max(worst, d)
    print("seed %d: max rel dev (no free scalar) = %.2e   (|Vp| range %.2e..%.2e)"
          % (seed, d, np.min(np.abs(Vp)), np.max(np.abs(Vp))))
print("PHASE A VERDICT:", "VALIDATED" if worst < 1e-10 else "FAILS", "(%.2e)" % worst)

print()
print("-" * 78)
print("PHASE A controls (must FAIL; same 3 tau):")
print("-" * 78)
for seed in (201, 202, 203):
    tau = sample_tau(seed)
    a = theta_first(tau, 4, N=5)
    Vd = theta22(tau, 4, N=5)                  # domain level-(2,2) (for controls c1/c4)
    Vp = theta22(tau / 2, 4, N=8)
    n = 16
    # (c1) the mission's naive block guess: codomain block^2 = T(domain block b),
    #      T(w)_al = (1/16) H(Hw)^2, for every pairing (b, bpr).
    Hm = np.array([[(-1) ** popc(chi & eps) for eps in range(n)] for chi in range(n)], float)
    def T(w):
        return (Hm @ ((Hm @ w) ** 2)) / 16
    devs_c1 = []
    for bpr in range(1, n):                    # bpr = 0 is the validated level-2 case
        row = [rel(T(Vd[:, b]), Vp[:, bpr] ** 2) for b in range(n)]
        devs_c1.append(min(row))
    # (c2) drop the bpr-twist (sign (-1)^{bpr.(al^eps)} -> +1)
    notw = np.array([[sum(a[e] * a[al ^ e] for e in range(n)) for al in range(n)] for bpr in range(n)], complex)
    d_c2 = dev0(notw, Vp ** 2)
    # (c3) mispair: a_{al^eps} -> a_{al^eps^1}
    misp = np.zeros((n, n), complex)
    for al in range(n):
        for bpr in range(n):
            misp[al, bpr] = sum((-1) ** popc(bpr & (al ^ e)) * a[e] * a[(al ^ e) ^ 1] for e in range(n))
    d_c3 = dev0(misp, Vp ** 2)
    # (c4) K1-style: use the domain SECOND-kind block c_eps = V[0,eps] instead of a
    c2nd = Vd[0, :]
    sec = np.zeros((n, n), complex)
    for al in range(n):
        for bpr in range(n):
            sec[al, bpr] = sum((-1) ** popc(bpr & (al ^ e)) * c2nd[e] * c2nd[al ^ e] for e in range(n))
    d_c4 = dev0(sec, Vp ** 2)
    print("seed %d: c1 naive-block (min over 16x15 pairings) = %.2e | c2 no-twist = %.2e | "
          "c3 mispair = %.2e | c4 second-kind domain = %.2e"
          % (seed, max(devs_c1), d_c2, d_c3, d_c4))

print()
print("=" * 78)
print("PHASE B: unbiased shifted-autocorrelation scan (24 tau, 10 targets, 16 shifts)")
print("=" * 78)
TARGETS = [(1, 0), (2, 0), (3, 0), (15, 0), (0, 1), (0, 2), (0, 15), (1, 2), (3, 12), (15, 15)]
taus = [sample_tau(300 + i) for i in range(24)]
As = [theta_first(t, 4, N=5) for t in taus]
Vps = [theta22(t / 2, 4, N=8) for t in taus]
Afeat = np.stack(As)                            # (24, 16)
for (al, bpr) in TARGETS:
    y = np.array([V[al, bpr] ** 2 for V in Vps])   # (24,)
    best = (None, np.inf); others = []
    for s in range(16):
        X = np.array([[Afeat[k, e] * Afeat[k, e ^ s] for e in range(16)] for k in range(24)])
        c, res, *_ = np.linalg.lstsq(X, y, rcond=None)
        r = np.linalg.norm(X @ c - y) / np.linalg.norm(y)
        if r < best[1]: best = (s, r, c)
        elif s != al: others.append(r)
    s, r, c = best
    # closed form: c_eps = (1/2)(-1)^{bpr.eps} (1 + (-1)^{bpr.al})  [min-norm; pair sums halved]
    cc = np.array([0.5 * (-1) ** popc(bpr & e) * (1 + (-1) ** popc(bpr & al)) for e in range(16)], complex)
    cdev = np.max(np.abs(c - cc)) / np.max(np.abs(cc)) if np.max(np.abs(cc)) > 0 else \
           np.max(np.abs(c))
    win = "OK" if s == al else "**WRONG SHIFT**"
    print("target (al=%2d, bpr=%2d): winning shift s=%2d (%s), residual %.2e; "
          "max resid other shifts %.2e; coef dev vs closed form %.2e"
          % (al, bpr, s, win, r, max(others), cdev))
