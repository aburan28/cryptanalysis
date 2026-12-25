"""P4' -- ARBITRARY KERNELS at level 4: a CLOSED procedure on the lifted level-(2,2) constants.

Pipeline for the kernel K = gamma<K0> (gamma in Sp_8(Z), K0 = <tau e_i/2> the standard kernel):
   V (lifted (2,2) constants at tau)  --T1 rules on LIFTED characteristics-->  V_gamma (at gamma.tau)
   -- (DUP)/(M) of impl_m5 -->  V'_gamma  (at (gamma.tau)/2)   = lifted (2,2) constants of A/K.
Validated against direct series for the generators and for random words (random kernels), to ~1e-15.
Controls: (i) the "naive" route -- applying S to the LEVEL-4 functions (period tau/4) -- leaves the
level-4 null-point family (quarter-integral first characteristics on a 16-fold torus); (ii) dropping
the mu_8 phase of S / the diag(B) term of T_B; (iii) anchor signs: the z=0 relations determine the 16
anchors up to the coset of {sign patterns of degree <= 2} (2^11 incl. global sign) -- also for
arbitrary kernels.   Run: python3 p4_structure.py
"""
import numpy as np, itertools, time
import theta_pt as tp, structure as st
from theta_pt import popc, bits, digs, code_c, code_u, add4, N2, N4, T2

def hdr(s): print("\n" + "=" * 78 + "\n" + s + "\n" + "=" * 78)
rng = np.random.default_rng(777)
tau = tp.sample_tau(31, lo=2.5, hi=3.5)
t0 = time.time()
V = tp.lvl22_const(tau); Q = tp.Q_of_V(V); zoo = st.gens(); names = [z[0] for z in zoo]

# ---------------------------------------------------------------- 1. generators
hdr("1. Structure-change rules on the LIFTED (2,2) arrays (16 x 256), generators vs direct series")
for name in ["S", "T_00", "T_01", "Dswap01", "Dshear01", "T_33", "Dswap23"]:
    nm, M, rule = next(z for z in zoo if z[0] == name)
    Vg = rule(V); Vdir = tp.lvl22_const(tp.siegel(M, tau))
    print("  %-9s  max dev (up to one global scalar) %.2e" % (name, tp.dev_scalar(Vdir, Vg)))
nm, M, rule = zoo[0]; Vdir = tp.lvl22_const(tp.siegel(M, tau))
print("  controls: S without e^{pi i al'.b'/2}: %.2e | T_00 with a spurious lift sign on b_full: %.2e" % (
    tp.dev_scalar(Vdir, np.array([[(-1) ** popc(al & code_u(digs(bp) % 2)) * V[code_u(digs(bp) % 2), code_c(bits(al))] for bp in range(N4)] for al in range(N2)])),
    tp.dev_scalar(tp.lvl22_const(tau + np.diag([1, 0, 0, 0])), np.array([[V[al, code_c((digs(bp) + np.diag([1,0,0,0]) @ bits(al) + np.array([1,0,0,0])) % 4)] * (-1) ** popc(al & code_u(((digs(bp) + np.diag([1,0,0,0]) @ bits(al) + np.array([1,0,0,0])) - (digs(bp) + np.diag([1,0,0,0]) @ bits(al) + np.array([1,0,0,0])) % 4) // 4)) * np.exp(-1j * np.pi * ((bits(al) / 2) @ np.diag([1, 0, 0, 0]) @ (bits(al) / 2)) - 1j * np.pi * (bits(al)[0] / 2)) for bp in range(N4)] for al in range(N2)]))))
print("  (the sign (-1)^{al'.bpr'} in S is vacuous: it is -1 only on odd old characteristics, which vanish)")

# ---------------------------------------------------------------- 2. the pitfall: S on the level-4 functions
hdr("2. The pitfall: applying S to the LEVEL-4 basis functions (period tau/4) leaves the family")
# correct: Q_S[b] = Theta[0;b/4](0 | (S.tau)/4) = sum_al V_S[al,b]
V_S = st.rule_S(V); Q_S = tp.Q_of_V(V_S); Q_S_dir = tp.lvl4_null(tp.siegel(M, tau))
print("  correct Q_S = sum_al V_S[al,:] vs series Theta[0;b/4](0|(-tau^-1)/4): %.2e (up to scalar)" % tp.dev_scalar(Q_S_dir, Q_S))
# naive: transform the level-4 functions themselves:  Theta[0;b/4](z|Om) -> Theta[b/4;0](.| -4 tau^-1)  (Om = tau/4, S.Om = -Om^-1 = -4 tau^-1)
Q_naive = np.array([tp.Torus(-4 * np.linalg.inv(tau)).theta(digs(j) / 4, np.zeros(4), np.zeros(4)) for j in range(N4)])
print("  naive   Theta[b/4;0](0|-4 tau^-1)  (S applied to the period tau/4): first chars are QUARTER-integral,")
print("          the torus has period -4 tau^-1 (16 x (tau/4)^-1 ...), and it is NOT proportional to Q_S: dev %.2e  -> outside the family" % tp.dev_scalar(Q_naive, Q_S))
print("          (the same failure is why Sec. 27.6 saw 'quarter-integral FIRST characteristics': S must be applied at period tau,")
print("           i.e. to the lifted (2,2) constants, where (a;b) -> (b;-a) is closed and the lift rule handles b in (Z/4)^4.)")

# ---------------------------------------------------------------- 3. random kernels: words
hdr("3. Random kernels K = gamma<K0>: V -> V_gamma -> (DUP)/(M) -> V'_gamma, vs direct series")
def random_word(length):
    return list(rng.choice(names, size=length, p=[1.0 / len(names)] * len(names)))
results = []
for trial in range(6):
    length = int(rng.integers(2, 6)); word = random_word(length)
    Vg, gamma = st.apply_word(V, word, zoo)
    tg = tp.siegel(gamma, tau)
    if tp.N_for(tg) > 18 or tp.N_for(tg / 2) > 22: continue
    Vg_dir = tp.lvl22_const(tg); dV = tp.dev_scalar(Vg_dir, Vg)
    Qg = tp.Q_of_V(Vg); dQ = tp.dev_scalar(tp.lvl4_null(tg), Qg)
    # the step with the TRUE anchor signs
    Vp_dir = tp.lvl22_const(tg / 2)
    a = Vg[:, 0].copy(); D = tp.dup(a); s_true = np.array([1 if (Vp_dir[al, 0] / np.sqrt(D[al])).real > 0 else -1 for al in range(N2)])
    Vp = tp.step_Vp(Vg, s_true); dVp = tp.dev_scalar(Vp_dir, Vp)
    Qp = tp.Q_of_V(Vp); dQp = tp.dev_scalar(tp.lvl4_null(tg / 2), Qp)
    results.append((word, dV, dQ, dVp, dQp, tg, Vg, Vp_dir, Vp, s_true))
    print("  kernel %-42s  V_gamma %.2e | Q_gamma %.2e | V'_gamma %.2e | Q'_gamma %.2e   [N(tau')=%d]" % (" ".join(word), dV, dQ, dVp, dQp, tp.N_for(tg)))
print("  WORST over %d random kernels: V_gamma %.2e, Q_gamma %.2e, V'_gamma %.2e, Q'_gamma %.2e" % (
    len(results), *[max(r[i] for r in results) for i in (1, 2, 3, 4)]))
# which kernel is it? check the kernel points: K_gamma = gamma K0 = <(gamma.tau) e_i / 2>
word, _, _, _, _, tg, Vg, Vp_dir, Vp, s_true = results[0]
print("  sanity: the codomain period is (gamma.tau)/2 with the standard structure there, i.e. the kernel of the step is")
print("          K = <(gamma.tau) e_i/2> = gamma.K0 in the original coordinates (impl_m4 convention): verified by the series match above.")

# ---------------------------------------------------------------- 4. anchors for arbitrary kernels: the coset
hdr("4. Anchor signs for arbitrary kernels: brute force 2^16 against the z=0 relations (all characters)")
E = np.array(list(itertools.product([1, -1], repeat=16)))
def viol_patterns(Vg, Vp_dir, ninst=40, seed=5):
    a = Vg[:, 0].copy(); D = tp.dup(a); M = tp.M_block(Vg); r = np.sqrt(D)
    W = np.zeros((N4, 16), complex)
    for j in range(N4):
        d = digs(j); bpr = code_u(d % 2); kd = code_u(d // 2)
        for al in range(16):
            if popc(al & bpr) % 2 == 0: W[j, al] = (-1) ** popc(al & kd) * M[al, bpr] / r[al]
    Qc = E @ W.T; Qt = tp.Q_of_V(Vp_dir)        # candidate codomain null points Q'(s) = sum_al s_al W[al,:]; Qt = truth
    rr = np.random.default_rng(seed); inst = []
    while len(inst) < ninst:
        m, i, j, k = [int(rr.integers(0, 256)) for _ in range(4)]; chi = int(rr.integers(1, 16))
        I = tp.instance(i, j, k, m, chi); l0 = tp.S_chi(Qt, I[0], I[1], chi) * tp.S_chi(Qt, I[2], I[3], chi); r0 = tp.S_chi(Qt, I[4], I[5], chi) * tp.S_chi(Qt, I[6], I[7], chi)
        if abs(l0) > 1e-6 and abs(r0) > 1e-6: inst.append(I)
    def S(Qv, i, j, chi): return sum((-1) ** popc(u & chi) * Qv[..., add4(i, T2[u])] * Qv[..., add4(j, T2[u])] for u in range(16))
    viol = np.zeros(65536)
    for (i, j, k, l, ip, jp, kp, lp, chi) in inst:
        L = S(Qc, i, j, chi) * S(Qc, k, l, chi); R = S(Qc, ip, jp, chi) * S(Qc, kp, lp, chi)
        viol += np.abs(L - R) ** 2 / (np.abs(L) + np.abs(R) + 1e-30) ** 2
    sol = np.where(viol < 1e-10)[0]
    return sol, viol
def anf_degree(x):
    coef = x.copy().astype(int)
    for i in range(4):
        for a in range(16):
            if (a >> i) & 1: coef[a] ^= coef[a ^ (1 << i)]
    return max([popc(a) for a in range(16) if coef[a]] + [0])
for word, _, _, _, _, tg, Vg, Vp_dir, Vp, s_true in results[:3]:
    sol, viol = viol_patterns(Vg, Vp_dir)
    idx_true = int(np.sum((s_true < 0).astype(int) * 2 ** np.arange(16)))
    # is the solution set = s_true * {deg<=2 patterns}?
    xt = (s_true < 0).astype(int)
    coset = np.array([anf_degree(((E[c] < 0).astype(int)) ^ xt) <= 2 for c in range(65536)])
    print("  kernel %-40s: zero-violation patterns %d (2^%.2f); truth inside: %s (viol %.1e); = s_true*{deg<=2}: %s; min viol outside: %.2f" % (
        " ".join(word), len(sol), np.log2(max(len(sol), 1)), idx_true in set(sol.tolist()), viol[idx_true], np.array_equal(coset, viol < 1e-10), viol[~coset].min()))
print("  => for arbitrary kernels too, the 16 anchors are determined up to the 2^11 coset (2^10 projectively); the truth is in it.")
print("     control: a single-row flip of the true pattern has violation ~1 (detected) -- see the 'min viol outside' column.")
print("\ntotal time %.0fs" % (time.time() - t0))
