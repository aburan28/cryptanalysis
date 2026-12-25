"""P1/P2 (supporting material): point coordinates, 2-torsion translation, kernel points, and the
Riemann relations (C-R eq.(3) with arguments, eq.(4) differential addition) at level 4, genus 4.
Every check has a failing control.  Run: python3 p1p2_points.py"""
import numpy as np, itertools
import theta_pt as tp
NP = 9   # grid half-width for point evaluations (center shift <= ~1.5; exp(-pi*0.375*7.5^2) = 3e-31)
def l4p(z, N=NP): return tp.lvl4_point(tau, z, N)
from theta_pt import popc, bits, digs, code_c, code_u, add4, sub4, neg4, T2, C4, B2, N2, N4

def hdr(s): print("\n" + "=" * 78 + "\n" + s + "\n" + "=" * 78)
rng = np.random.default_rng(2026)
tau = tp.sample_tau(11)
Q = tp.lvl4_null(tau); V = tp.lvl22_const(tau)
sc = np.abs(Q).max()
def floor_reldev(l, r, floor): return abs(l - r) / max(abs(l), abs(r), floor)

# ---------------------------------------------------------------- P1(a) translation by 2-torsion
hdr("P1(a) translation by 2-torsion t = tau.d/2 + d'/2:  theta_b(z+t) = exp(-pi i d'tau d - 4 pi i d'z - pi i d'b) theta_{b+2d'}(z)")
worst = 0; wc1 = wc2 = wc3 = 0
for trial in range(6):
    z = rng.uniform(-0.3, 0.3, 4) + 1j * rng.uniform(-0.3, 0.3, 4)
    d = rng.integers(0, 2, 4); dp = rng.integers(0, 2, 4)
    t = tau @ (d / 2) + dp / 2
    direct = tp.lvl4_point(tau, z + t); base = tp.lvl4_point(tau, z)
    shifted = np.array([base[add4(j, code_c(2 * dp))] for j in range(N4)])
    phase = np.exp(-1j * np.pi * (d @ (tau @ d)) - 4j * np.pi * (d @ z) - 1j * np.pi * (C4 @ d))   # (b.d) per index b
    worst = max(worst, np.abs(direct - phase * shifted).max() / np.abs(direct).max())
    c1 = np.exp(-1j * np.pi * (d @ (tau @ d)) - 4j * np.pi * (d @ z))            # control 1: drop (-1)^{b.d}
    wc1 = max(wc1, np.abs(direct - c1 * shifted).max() / np.abs(direct).max())
    wrong = np.array([base[add4(j, code_c(2 * ((dp + np.eye(4, dtype=int)[0]) % 2)))] for j in range(N4)])   # control 2: wrong d' (+ e_0)
    wc2 = max(wc2, np.abs(direct - phase * wrong).max() / np.abs(direct).max())
    c3 = np.exp(-1j * np.pi * (d @ (tau @ d)) - 1j * np.pi * (C4 @ d))            # control 3: drop exp(-4 pi i d.z)
    wc3 = max(wc3, np.abs(direct - c3 * shifted).max() / np.abs(direct).max())
print("validated: max rel dev %.2e over 6 random (z, d, d'), all 256 b" % worst)
print("controls: drop (-1)^{b.d} %.2e | wrong d' (shift +e_0) %.2e | drop exp(-4pi i d.z) %.2e" % (wc1, wc2, wc3))

# the literal task form theta_b(z+t) = phase * Theta[d/2; b/4 + d'/2](z, tau/4): it is a LEVEL-8 function
T4 = tp.Torus(tau / 4)
z = rng.uniform(-0.3, 0.3, 4) + 1j * rng.uniform(-0.3, 0.3, 4); d = np.array([1, 0, 1, 1]); dp = np.array([0, 1, 0, 1])
t = tau @ (d / 2) + dp / 2
lhs = tp.lvl4_point(tau, z + t, NP)
rhs_task = np.array([T4.theta(d / 2, digs(j) / 4 + dp / 2, z) for j in range(N4)])       # Theta[d/2; b/4+d'/2](z|tau/4)
rhs_ok = tp.lvl4_point(tau, z, NP); rhs_ok = np.array([rhs_ok[add4(j, code_c(2 * dp))] for j in range(N4)])
ph_ok = np.exp(-1j * np.pi * (d @ (tau @ d)) - 4j * np.pi * (d @ z) - 1j * np.pi * (C4 @ d))
ratio_task = lhs / rhs_task; ratio_ok = lhs / (ph_ok * rhs_ok)
ratio_task = ratio_task[np.abs(rhs_task) > 1e-6 * np.abs(rhs_task).max()]
print("literal task form Theta[d/2; b/4+d'/2](z|tau/4): ratio lhs/rhs spread over b = %.2e  (NOT a common phase -> FAILS)" % (np.abs(ratio_task - ratio_task[0]).max() / np.abs(ratio_task[0])))
print("corrected form  Theta[0;   b/4+d'/2](z|tau/4) = theta_{b+2d'}(z): ratio spread = %.2e, phase = %.6f" % (np.abs(ratio_ok - ratio_ok[0]).max() / np.abs(ratio_ok[0]), ratio_ok[0]))
print("   (the task's formula has a typo: the first characteristic of the RHS must be 0, not d/2)")

# ---------------------------------------------------------------- P1(b) kernel points of the standard kernel
hdr("P1(b) kernel points e_i = tau e_i/2 (standard kernel K0): theta_b(e_i) = exp(-pi i tau_ii) (-1)^{b_i} Q[b]")
worst = 0; wc = 0; wt = 0
for i in range(4):
    direct = tp.lvl4_point(tau, tau[:, i] / 2, NP)
    formula = np.exp(-1j * np.pi * tau[i, i]) * (-1.0) ** C4[:, i] * Q
    worst = max(worst, np.abs(direct - formula).max() / np.abs(direct).max())
    wc = max(wc, np.abs(direct - np.exp(-1j * np.pi * tau[i, i]) * Q).max() / np.abs(direct).max())     # control: no (-1)^{b_i}
    task = np.array([T4.theta(np.eye(4)[i] / 2, digs(j) / 4, np.zeros(4)) for j in range(N4)])         # Theta[e_i/2; b/4](0|tau/4)
    msk = np.abs(task) > 1e-6 * np.abs(task).max(); r = direct[msk] / task[msk]
    wt = max(wt, np.abs(r - r[0]).max() / np.abs(r[0]))                                                     # is the ratio a common phase?
print("validated: max rel dev %.2e (4 kernel points x 256 coordinates); phase_i(b) = exp(-pi i tau_ii)(-1)^{b_i}: root of unity x common factor" % worst)
print("control: without (-1)^{b_i}: %.2e" % wc)
print("task's  theta_b(e_i) = phase_i(b) * Theta[e_i/2; b/4](0|tau/4):  ratio not constant -> %.2e  (FAILS; Theta[e_i/2;b/4](0|tau/4) is level-8 data, see P1(d))" % wt)

# ---------------------------------------------------------------- P1(c) all 4-torsion tau-shifts are monomial images of Q
hdr("P1(c) 4-torsion points tau m/4 + n/4 (m,n in Z^4): theta_b = exp(-pi i m'tau m/4) e^{-pi i m.(b+n)/2} Q[b+n]")
worst = 0; wc = 0
for trial in range(4):
    m = rng.integers(0, 4, 4); n = rng.integers(0, 4, 4)
    direct = tp.lvl4_point(tau, tau @ (m / 4) + n / 4, NP)
    bn = np.array([digs(add4(j, code_c(n))) for j in range(N4)])
    ok = np.exp(-1j * np.pi * (m @ (tau @ m)) / 4) * np.exp(-0.5j * np.pi * (bn @ m)) * np.array([Q[add4(j, code_c(n))] for j in range(N4)])
    bad = np.exp(-1j * np.pi * (m @ (tau @ m)) / 4) * np.array([Q[add4(j, code_c(n))] for j in range(N4)])   # drop the mu_4 phase
    worst = max(worst, np.abs(direct - ok).max() / np.abs(direct).max()); wc = max(wc, np.abs(direct - bad).max() / np.abs(direct).max())
print("validated: %.2e ; control (drop e^{-pi i m.b/2}): %.2e" % (worst, wc))

# ---------------------------------------------------------------- P1(d) 8-torsion lifts tau m/8 are NOT monomial images
hdr("P1(d) 8-torsion lifts T''_m = tau m/8: NOT in the span of the Heisenberg (monomial) images of Q  (level-8 data)")
# a monomial image (phase * diagonal mu_4/8 pattern * permutation of Q) preserves the MULTISET of |coordinates|;
# compare sorted magnitude vectors (the Heisenberg span of Q is all of C^256, so a linear-span test is vacuous).
def magdev(y):
    sy, sq = np.sort(np.abs(y)), np.sort(np.abs(Q)); msk = sq > 1e-9 * sq.max()
    r = sy[msk] / sq[msk]; return np.abs(r - np.median(r)).max() / np.median(r)      # spread of |y|/|Q| (sorted): 0 iff monomial image
print("  sorted-magnitude deviation from Q:  (0 = monomial image of Q)")
for m in ([1, 0, 0, 0], [0, 1, 1, 0], [1, 1, 1, 1]):
    y = tp.lvl4_point(tau, tau @ (np.array(m) / 8)); y4 = tp.lvl4_point(tau, tau @ (np.array(m) / 4))
    print("  m=%s : 8-torsion tau m/8 : %.2e   (NOT a monomial image: level-8 data)   |  control 4-torsion tau m/4 : %.2e"
          % (m, magdev(y), magdev(y4)))

# ---------------------------------------------------------------- P2 eq (3) with arguments and eq (4)
hdr("P2 Riemann relations at level 4 with ARGUMENTS (C-R eq.(3)) and differential addition (eq.(4))")
def rpt(): return rng.uniform(-0.25, 0.25, 4) + 1j * rng.uniform(-0.25, 0.25, 4)
floor = 1e-3 * sc ** 2
def inst(chi=None):
    i, j, k, m = [int(rng.integers(0, N4)) for _ in range(4)]
    return tp.instance(i, j, k, m, int(rng.integers(0, N2)) if chi is None else chi)
w3 = 0; n3 = 0; w3c = 0
for _ in range(80):
    x1, y1, u1, z = rpt(), rpt(), rpt(), rpt(); v1 = 2 * z - x1 - y1 - u1
    I = inst(); i, j, k, l, ip, jp, kp, lp, chi = I
    X1, Y1, U1, V1 = (l4p(p) for p in (x1, y1, u1, v1))
    X2, Y2, U2, V2 = (l4p(p) for p in (z - x1, z - y1, z - u1, z - v1))
    lhs, rhs = tp.riemann3(X1, Y1, U1, V1, X2, Y2, U2, V2, I)
    if max(abs(lhs), abs(rhs)) < floor: continue
    n3 += 1; w3 = max(w3, tp.reldev(lhs, rhs))
    # control: wrong embedding of Z(2) in Z(4): t in {0,1}^4 instead of {0,2}^4 (the Sec.24 control)
    lhs_b = sum((-1) ** popc(u & chi) * X1[add4(i, code_c(bits(u)))] * Y1[add4(j, code_c(bits(u)))] for u in range(N2)) \
          * sum((-1) ** popc(u & chi) * U1[add4(k, code_c(bits(u)))] * V1[add4(l, code_c(bits(u)))] for u in range(N2))
    rhs_b = sum((-1) ** popc(u & chi) * X2[add4(ip, code_c(bits(u)))] * Y2[add4(jp, code_c(bits(u)))] for u in range(N2)) \
          * sum((-1) ** popc(u & chi) * U2[add4(kp, code_c(bits(u)))] * V2[add4(lp, code_c(bits(u)))] for u in range(N2))
    w3c = max(w3c, tp.reldev(lhs_b, rhs_b))
print("eq.(3): %d non-degenerate instances (random chi incl. nontrivial), max relative deviation %.2e   [VALIDATED]" % (n3, w3))
print("control (Z(2) embedded as {0,1}^4 instead of {0,2}^4): %.2e   [FAILS as it must]" % w3c)
w4 = 0; n4 = 0; wc4a = wc4b = 0
for _ in range(80):
    x, y = rpt(), rpt(); I = inst()
    XY, XMY, X, Y = (l4p(p) for p in (x + y, x - y, x, y))
    lhs, rhs = tp.riemann4(XY, XMY, Q, Y, X, I)
    if max(abs(lhs), abs(rhs)) < floor: continue
    n4 += 1; w4 = max(w4, tp.reldev(lhs, rhs))
    i, j, k, l, ip, jp, kp, lp, chi = I
    lhs_a = tp.B_chi(XY, XMY, i, j, chi) * tp.S_chi(Q, k, l, chi); rhs_a = tp.B_chi(Y, Y, ip, jp, chi) * tp.B_chi(X, X, kp, lp, chi)
    wc4a = max(wc4a, tp.reldev(lhs_a, rhs_a))                  # control: +i' instead of -i'
    sw = lambda v: np.array([v[code_c(digs(j)[::-1])] for j in range(N4)])   # control: MSB<->LSB index swap of the point
    lhs_b = tp.B_chi(sw(XY), sw(XMY), i, j, chi) * tp.S_chi(Q, k, l, chi); rhs_b = tp.B_chi(sw(Y), sw(Y), neg4(ip), jp, chi) * tp.B_chi(sw(X), sw(X), kp, lp, chi)
    wc4b = max(wc4b, tp.reldev(lhs_b, rhs_b))
print("eq.(4): %d non-degenerate instances, max relative deviation %.2e   [VALIDATED]" % (n4, w4))
# convergence of the point evaluations
zz = rpt(); print("convergence N=9 vs N=12 for lvl4_point: %.2e" % (np.abs(tp.lvl4_point(tau, zz, 12) - tp.lvl4_point(tau, zz, 9)).max() / np.abs(tp.lvl4_point(tau, zz, 12)).max()))
print("controls: +i' instead of -i': %.2e | MSB/LSB-swapped point indices: %.2e   [FAIL as they must]" % (wc4a, wc4b))
print("\nindex conventions verified: base-4 digit i = coordinate i (LSB = coord 0); t in {0,2}^4 coded t = 2u, u in (Z/2)^4;")
print("chi(t) = (-1)^{u.chi}; i'+j'+k'+l' = 2m digitwise mod 4 with i' = m-i etc.; theta_{-b}(z) = theta_b(-z);")
print("eq.(4) RHS first factor uses the index -i' (not i').")
