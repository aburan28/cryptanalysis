"""T2: COMPOSITION end-to-end, standard kernel, genus 4 (+ genus-1 anchor).

Pipeline (v2, minimal signs):
  Q  (domain level-4 null, at tau/4)
  -> V   (D1: all 256 domain level-(2,2) constants; linear, sign-free)
  -> a = V[:,0], D[al] = V'[al,0]^2  (duplication: bilinear, sign-free)
  -> M[al,bpr] = V'[al,0]*V'[al,bpr] (same-alpha addition: bilinear in V, sign-free)
  -> b_al = s_al * sqrt(D[al])       (16 ANCHOR SIGNS ONLY - the level-2 sign problem;
                                      over C: path-transported along base->tau segment)
  -> V'[al,bpr] = M[al,bpr]/b_al     (all other 120 signs INTRINSIC)
  -> Q'  (D2 with lifts)
Validated against direct Q'[j] = Theta[0;c/4](0|tau/8) on 6 fresh tau + 1 robustness tau.
The M relation is validated in its own right (with a no-phase control), and the
internal consistency M^2 = D (x) D[.,0] is checked (no direct codomain data involved).
Controls: (A) wrong lifts in D2; (B) no phase in M; (C) one flipped anchor sign;
(D) mispaired duplication. Convergence checks. Downstream: Igusa J from composed Q'.
"""
import numpy as np, itertools
from theta_core import (popc, sample_tau, theta_first, theta22, lvl4_null,
                        dup_pred, a_from_Q, Qp_from_Vp, c_bits, V_full_from_Q,
                        M_block, dup_col0)

def dev(x, y):
    m = np.abs(y) > 1e-8 * np.max(np.abs(y))
    return np.max(np.abs(x[m] - y[m])) / np.max(np.abs(y))

def anchors(tau, g=4, N=5):
    """D[al](tau) = V'[al,0]^2 from direct a-series (for path transport)."""
    a = theta_first(tau, g, N=N)
    return dup_col0(a, g)

def transport_anchor_signs(tau0, tau1, s0, g=4, nsteps=200, N=5):
    """Transport the 16 branch signs of sqrt(D[al]) along the segment tau0->tau1
    (D = V'^2 is exact; V' is a global holomorphic square root, so the continuous
    transport computes V'(tau1) exactly; flips are detected against the principal branch)."""
    sigma = s0.copy()
    r_prev = np.sqrt(anchors(tau0, g, N))
    for k in range(1, nsteps + 1):
        t = tau0 + (tau1 - tau0) * (k / nsteps)
        r = np.sqrt(anchors(t, g, N))
        flip = np.real(np.conj(r_prev) * r) < 0
        sigma[flip] = -sigma[flip]
        r_prev = r
    return sigma

def compose_v2(tau, s_al, g=4, NQ=9, nophase=False, mispair=False, flip=None):
    Q = lvl4_null(tau, g, N=NQ)
    V = V_full_from_Q(Q, g)
    a = V[:, 0].copy()
    if mispair:
        n = 1 << g
        D = np.array([sum(a[e] * a[(al ^ e) ^ 1] for e in range(n)) for al in range(n)], complex)
    else:
        D = dup_col0(a, g)
    M = M_block(V, g, phase=not nophase)
    ss = s_al.copy()
    if flip is not None:
        ss[flip] = -ss[flip]
    b = ss * np.sqrt(D)                      # 16 anchors = codomain level-2 null point
    Vp = np.zeros((1 << g, 1 << g), complex)
    for al in range(1 << g):
        for bpr in range(1 << g):
            if abs(D[0]) > 0 and abs(b[al]) > 1e-8 * np.max(np.abs(b)) and \
               popc(al & bpr) % 2 == 0:
                Vp[al, bpr] = M[al, bpr] / b[al]
    return Qp_from_Vp(Vp, g), Q, V, a, D, M, b, Vp

print("=" * 78)
print("T2: composition Q -> V -> (D, M) -> anchors b (16 signs) -> V' -> Q'  (genus 4)")
print("=" * 78)
tau0 = sample_tau(101)
# base anchor signs from direct codomain level-2 null at tau0/2
b0_dir = theta22(tau0 / 2, 4, N=8)[:, 0]
D0 = anchors(tau0)
s0 = b0_dir / np.sqrt(D0)
print("base tau (seed 101): 16 anchor signs s_al =", np.array2string(
      np.round(s0.real).astype(int), max_line_width=100))
print("                      max ||s|-1| = %.2e ; |b0| range %.2e..%.2e"
      % (np.max(np.abs(np.abs(s0) - 1)), np.min(np.abs(b0_dir)), np.max(np.abs(b0_dir))))

print("\nVALIDATION of the M relation itself (2 tau, direct codomain products):")
for seed in (201, 202):
    tau = sample_tau(seed)
    Q = lvl4_null(tau, 4, N=9)
    V = V_full_from_Q(Q, 4)
    M = M_block(V, 4)
    Mnp = M_block(V, 4, phase=False)
    Vp_dir = theta22(tau / 2, 4, N=8)
    prod = np.outer(Vp_dir[:, 0], np.ones(16)) * Vp_dir     # prod[al,bpr]=V'[al,0]V'[al,bpr]
    D = dup_col0(V[:, 0], 4)
    Dfull = dup_pred(V[:, 0], 4)
    cons = np.max(np.abs(M ** 2 - D[:, None] * Dfull)) / np.max(np.abs(M)) ** 2
    # NOTE: the phase (-1)^{eps.bpr} in M is VACUOUS: on the support (eps.bpr and
    # (al^eps).bpr both even) it is +1; verified: phase-free M equals M (both 1e-15).
    Mmp = np.zeros((16, 16), complex)                          # control: mispaired M
    for al in range(16):
        for bpr in range(16):
            Mmp[al, bpr] = sum(V[(al ^ e) ^ 1, bpr] * V[e, bpr] for e in range(16))
    print("  seed %d: |M - V'dir[.,0]V'dir| = %.2e | M^2 = D[al]*D[al,bpr]: %.2e "
          "| control mispair: %.2e" % (seed, dev(M, prod), cons, dev(Mmp, prod)))

worst = {"legD1": 0, "M": 0, "anchors": 0, "Vp": 0, "full": 0}
print("\nFRESH TAUS (seeds 102..107), signs path-transported from base:")
for seed in range(102, 108):
    tau = sample_tau(seed)
    s_al = transport_anchor_signs(tau0, tau, s0)
    nflip = int(np.sum(s_al != s0))
    Qp, Q, V, a, D, M, b, Vp = compose_v2(tau, s_al)
    a_dir = theta_first(tau, 4, N=5)
    Vp_dir = theta22(tau / 2, 4, N=8)
    Qp_dir = lvl4_null(tau / 2, 4, N=12)
    dD1 = dev(a, a_dir); dM = dev(M, np.outer(Vp_dir[:, 0], np.ones(16)) * Vp_dir)
    dan = dev(b, Vp_dir[:, 0]); dV = dev(Vp, Vp_dir); dF = dev(Qp, Qp_dir)
    dD2 = dev(Qp_from_Vp(Vp_dir, 4), Qp_dir)     # D2 leg isolated
    for k, v in (("legD1", dD1), ("M", dM), ("anchors", dan), ("Vp", dV), ("full", dF)):
        worst[k] = max(worst[k], v)
    print("  seed %d: D1 %.2e | M %.2e | anchors %.2e | V'(all 256) %.2e | D2(iso) %.2e "
          "| FULL Q' %.2e | anchor flips vs base: %d/16"
          % (seed, dD1, dM, dan, dV, dD2, dF, nflip))
print("WORST: D1 %.2e  M %.2e  anchors %.2e  V' %.2e  FULL %.2e"
      % (worst["legD1"], worst["M"], worst["anchors"], worst["Vp"], worst["full"]))
print("FULL COMPOSITION VERDICT (target 1e-10):",
      "VALIDATED" if worst["full"] < 1e-10 else "FAILS")

print("\nROBUSTNESS tau (Im diag in [1.5,2.7]; larger cutoffs):")
tau = sample_tau(109, lo=1.5, hi=2.7)
s_al = transport_anchor_signs(tau0, tau, s0)
Qp, *_ = compose_v2(tau, s_al, NQ=12)
Qp_dir = lvl4_null(tau / 2, 4, N=16)
print("  full composition dev = %.2e (direct Q' at N=16); direct-Q' N=12 vs 16: %.2e"
      % (dev(Qp, Qp_dir), dev(lvl4_null(tau / 2, 4, N=12), Qp_dir)))

print("\nCONTROLS (seed 102, must FAIL):")
tau = sample_tau(102)
s_al = transport_anchor_signs(tau0, tau, s0)
Qp_dir = lvl4_null(tau / 2, 4, N=12)
Vp_dir = theta22(tau / 2, 4, N=8)
Qp_nolift = np.zeros(256, complex)               # (A) drop (-1)^{al.k} in D2
for j in range(256):
    bpr, k = c_bits(j, 4)
    Qp_nolift[j] = sum(Vp_dir[al, bpr] for al in range(16))
print("  (A) wrong lifts in D2:            %.2e" % dev(Qp_nolift, Qp_dir))
QB, *_ = compose_v2(tau, s_al, nophase=True)   # NOTE: expected to PASS (phase vacuous)
QB2 = None
# (B') wrong domain second-characteristic block in M
Q_ = lvl4_null(tau, 4, N=9); V_ = V_full_from_Q(Q_, 4)
Mwrong = np.zeros((16, 16), complex)
for al in range(16):
    for bpr in range(16):
        Mwrong[al, bpr] = sum(V_[al ^ e, bpr ^ 1] * V_[e, bpr ^ 1] for e in range(16))
a_ = V_[:, 0]; D_ = dup_col0(a_, 4)
b_ = s_al * np.sqrt(D_)
Vp_w = np.zeros((16, 16), complex)
for al in range(16):
    for bpr in range(16):
        if abs(b_[al]) > 1e-8 * np.max(np.abs(b_)) and popc(al & bpr) % 2 == 0:
            Vp_w[al, bpr] = Mwrong[al, bpr] / b_[al]
QB2 = Qp_from_Vp(Vp_w, 4)
print("  (B) phase-free M (vacuous, must PASS):   %.2e" % dev(QB, Qp_dir))
print("  (B') wrong domain block in M (must FAIL): %.2e" % dev(QB2, Qp_dir))
QC = compose_v2(tau, s_al, flip=3)[0]
print("  (C) flipped anchor sign s_3:      %.2e" % dev(QC, Qp_dir))
QD = compose_v2(tau, s_al, mispair=True)[0]
print("  (D) mispaired duplication:        %.2e" % dev(QD, Qp_dir))

print("\nGENUS-1 ANCHOR (v2 composition, g=1):")
t0 = np.array([[0.31 + 1.7j]])
b0 = theta22(t0 / 2, 1, N=90)[:, 0]
D0g1 = anchors(t0, 1, N=60)
s0g1 = b0 / np.sqrt(D0g1)
print("  base anchor signs = [%s]" % ", ".join("%+d" % int(round(x.real)) for x in s0g1))
for tt in (np.array([[-0.22 + 2.45j]]), np.array([[0.40 + 2.90j]])):
    sg = transport_anchor_signs(t0, tt, s0g1, g=1, N=60)
    Qp, *_ = compose_v2(tt, sg, g=1, NQ=120)
    Qp_dir = lvl4_null(tt / 2, 1, N=200)
    print("  tau = %.2f%+.2fi: full composition Q' dev = %.2e" %
          (tt[0, 0].real, tt[0, 0].imag, dev(Qp, Qp_dir)))

print("\nDOWNSTREAM: Igusa J from composed Q' vs direct Q' (seed 102):")
tau = sample_tau(102)
s_al = transport_anchor_signs(tau0, tau, s0)
Qp, *_ = compose_v2(tau, s_al)
Qp_dir = lvl4_null(tau / 2, 4, N=12)
def rows(M): return tuple(sum(M[i][j] << i for i in range(4)) for j in (0, 1))
m = [rows([[1, 1], [0, 0], [1, 1], [0, 0]]), rows([[0, 1], [0, 0], [0, 0], [1, 0]]),
     rows([[0, 1], [0, 0], [1, 1], [1, 1]])]
n = [rows([[0, 1], [0, 1], [0, 1], [1, 0]]), rows([[0, 0], [0, 0], [1, 0], [1, 1]]),
     rows([[0, 1], [0, 0], [1, 1], [0, 1]])]
add = lambda c, d: (c[0] ^ d[0], c[1] ^ d[1])
Ngrp = [((a_ * n[0][0]) ^ (b_ * n[1][0]) ^ (c_ * n[2][0]), (a_ * n[0][1]) ^ (b_ * n[1][1]) ^ (c_ * n[2][1]))
        for a_ in (0, 1) for b_ in (0, 1) for c_ in (0, 1)]
cosets = [sorted(add(mi, x) for x in Ngrp) for mi in m]
def V_from_Q(Q, al, bpr, g=4):
    tot = 0j
    for be in range(1 << g):
        c = sum((((bpr >> i) & 1) + 2 * ((be >> i) & 1)) % 4 << (2 * i) for i in range(g))
        tot += (-1) ** popc(al & be) * Q[c]
    return tot / (1 << g)
def J_of(Q):
    pis = []
    for cs in cosets:
        p = 1.0 + 0j
        for (mp, mpp) in cs:
            p *= V_from_Q(Q, mp, mpp, 4)
        pis.append(p)
    p1, p2, p3 = pis
    return p1 * p1 + p2 * p2 + p3 * p3 - 2 * (p1 * p2 + p1 * p3 + p2 * p3), max(abs(x) for x in pis)
Jc, sc = J_of(Qp); Jd, sd = J_of(Qp_dir)
print("  |J(composed)|/scale^2 = %.3e , |J(direct)|/scale^2 = %.3e  (pi scale %.3e)"
      % (abs(Jc) / sc ** 2, abs(Jd) / sd ** 2, sc))
