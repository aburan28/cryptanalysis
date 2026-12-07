# impl_m4/t2_bfs.py -- TASK T2
# (a) Numerical reconciliation of Dartois Thm 12 / Remark 18 with the classical T1 layer:
#     for M = [[I,0],[beta,I]] in Sp_8(Z/4) arrangement (= Siegel T_beta) with beta symmetric,
#     beta = 0 mod 2, diag(beta) = 0 mod 4 (Gamma(2,4) part), Thm 12/Rem 18 give the DIAGONAL action
#         theta'_i = zeta_8^{-<i|beta i>} theta_i   (up to projective lambda)
#     on the level-2 null point.  We verify the classical (T1) formula produces exactly this:
#         theta[d/2;0](0|tau+beta) = zeta_8^{-<d|beta d>} theta[d/2;0](0|tau)   for all 16 d.
# (b) The 2295 maximal isotropic kernels: enumerate all Lagrangians of F_2^8 (form m.n' + n.m'),
#     and show a SMALL fixed generator set of Sp_8(Z) (with validated T1 multiplier rules) reaches
#     every kernel from the standard one by BFS on the Sp_8(F_2)-action -- i.e. the structure
#     change realizing any kernel is an explicit word in the generators (the "finite list").
# (c) General-kernel end-to-end (bonus): for random Lagrangians L, gamma = BFS word, verify
#     T1 for gamma (kappa-level, matched) + the Hadamard step at gamma.Omega, and the composed
#     closed-form multiplier prediction (measuring the mu_2 branch defect).
import numpy as np, itertools
from collections import deque, Counter
from common import *
from t1_tables import match, cf_TB, cf_S, cf_D, B_diag, B_e12, B_mix, B_g24, \
    L_swap, L_mdet, L_shear, L_mix

# ------------------------------------------------------------------ (a) Thm 12 reconciliation
print("(a) Dartois Thm 12 / Rem 18 vs classical T1, Gamma(2,4) instance:")
zeta8 = np.exp(1j*np.pi/4)
for label, beta in [("beta = 2(E12+E21)", 2*(np.array([[0,1,0,0],[1,0,0,0],[0,0,0,0],[0,0,0,0]]))),
                    ("beta = 4 E11",      4*np.diag([1, 0, 0, 0]).astype(int) if False else
                                         np.diag([4, 0, 0, 0])),
                    ("beta = 2(E13+E31)+4E22", 2*np.array([[0,0,1,0],[0,0,0,0],[1,0,0,0],[0,0,0,0]],int)
                                               + np.diag([0,4,0,0]))]:
    assert beta.shape == (4, 4)
    M = SpT(beta)
    worst = 0.0
    for seed in (71, 72):
        t = sample_tau(seed)
        P, Q = Period(siegel_act(M, t)), Period(t)
        for d in range(16):
            i = np.array(bits(d), int)
            ipair = (i @ (beta @ i)) % 8                      # <i|beta i> in Z/8
            lhs = P.canon((bits(d), (0, 0, 0, 0)))
            rhs = zeta8**(-ipair) * Q.canon((bits(d), (0, 0, 0, 0)))
            worst = max(worst, abs(lhs-rhs)/max(abs(lhs), 1e-300))
    print("    %-26s max |theta[d/2;0](0|tau+beta) - zeta8^{-<d|beta d>} theta[d/2;0](0|tau)| / |.| = %.1e"
          % (label, worst))

# ------------------------------------------------------------------ (b) Lagrangians + BFS
print("\n(b) The 2295 kernels and the structure-change generator set:")
def span_from_basis(rows):
    s = {0}
    for v in rows:
        s |= {x ^ v for x in list(s)}
    return frozenset(s)

def all_lagrangians():
    lags = set()
    for piv in itertools.combinations(range(8), 4):           # RREF enumeration of 4-dim subspaces
        freecols = [c for c in range(8) if c not in piv]
        nbits = [sum(1 for p in piv if p < c) for c in freecols]
        for assg in itertools.product(*[range(1 << nb) for nb in nbits]):
            G = np.zeros((4, 8), int)
            for r, p in enumerate(piv):
                G[r, p] = 1
            for c, nb, a in zip(freecols, nbits, assg):
                for j in range(nb):
                    if (a >> j) & 1:
                        G[j, c] = 1
            # isotropy of the row space:  G J2 G^T = 0  (J2 = [[0,I],[I,0]], char 2)
            JJ = np.zeros((8, 8), int); JJ[:4, 4:] = np.eye(4, dtype=int); JJ[4:, :4] = np.eye(4, dtype=int)
            if np.all((G @ JJ @ G.T) % 2 == 0):
                lags.add(span_from_basis([int("".join(map(str, G[r][::-1])), 2) for r in range(4)]))
    return lags

LAGS = all_lagrangians()
print("    Lagrangians of F_2^8 found: %d  (expect 2295 = prod(2^i+1))" % len(LAGS))
assert len(LAGS) == 2295

# generator set (integral, T1 rules validated in t1_tables.py); action on Lagrangians mod 2
def Tsym(i, j):                                                # E_ij + E_ji
    B = np.zeros((4, 4), int); B[i, j] = B[j, i] = 1; return SpT(B)
def Tdiag(i):
    B = np.zeros((4, 4), int); B[i, i] = 1; return SpT(B)
GEN = [("S", SpS(), cf_S(), lambda t: complex(np.linalg.det(-t)))]
for i in range(4):
    GEN.append(("T_{E%d%d}" % (i+1, i+1), Tdiag(i), cf_TB(np.diag([int(k == i) for k in range(4)])),
                lambda t: 1+0j))
for i, j in itertools.combinations(range(4), 2):
    B = np.zeros((4, 4), int); B[i, j] = B[j, i] = 1
    GEN.append(("T_{E%d%d+E%d%d}" % (i+1, j+1, j+1, i+1), Tsym(i, j), cf_TB(B), lambda t: 1+0j))
for nm, L in [("D_shear01", np.eye(4, dtype=int) | np.array([[0,1,0,0],[0,0,0,0],[0,0,0,0],[0,0,0,0]], int)),
              ("D_swap01", L_swap), ("D_swap12", np.eye(4, dtype=int)[[1, 0, 2, 3]])]:
    GEN.append((nm, SpD(L), cf_D(L), lambda t, L=L: complex(1.0/np.linalg.det(L))))

def act(M2, lag):
    out = []
    for p in lag:
        v = np.array([(p >> k) & 1 for k in range(8)], int)
        w = (M2 @ v) % 2
        out.append(int(sum(int(b) << k for k, b in enumerate(w))))
    return frozenset(out)

L0 = frozenset(range(16))                                      # {(m;0)} = standard kernel K0
parent = {L0: None}; word = {L0: ()}; gam = {L0: np.eye(8, dtype=int)}
dq = deque([L0])
while dq:
    L = dq.popleft()
    for gi, (nm, M, rule, detfun) in enumerate(GEN):
        L2 = act(M % 2, L)
        if L2 not in parent:
            parent[L2] = (L, gi); word[L2] = word[L] + (gi,)
            gam[L2] = M @ gam[L]
            dq.append(L2)
print("    BFS from K0 over %d generators: reached %d/%d Lagrangians, max word length %d"
      % (len(GEN), len(parent), len(LAGS), max(len(w) for w in word.values())))
assert set(parent) == LAGS, "generator set does not realize all kernels"
hist = Counter(len(w) for w in word.values())
print("    word-length histogram:", dict(sorted(hist.items())))
# sanity: the K1 kernel (n-part) should be reached by S alone
L1 = frozenset(16*n for n in range(16))                       # {(0;n)}
print("    K1 = n-part: word = %s (expect just S)" % [GEN[g][0] for g in word[L1]], flush=True)

# ------------------------------------------------------------------ (c) general-kernel end-to-end
def match_first(M, detfun, taus):
    """source = FIRST-kind (16), targets = EVEN (136): remap d -> j, kappa pinned at TAU0."""
    T = [Period(siegel_act(M, t)) for t in taus]; S = [Period(t) for t in taus]
    Tv = [P.canon_all(FIRST) for P in T]; Sv = [P.canon_all(EVEN) for P in S]
    W = [np.outer(Tv[k], 1.0/Sv[k])**2/complex(detfun(taus[k])) for k in (0, 1)]
    big = np.abs(Sv[0]) > 1e-7*np.max(np.abs(Sv[0]))
    remap = {}; worst = 0.0
    for i in range(16):
        cand = [(abs(W[0][i, j]-W[1][i, j])/abs(W[0][i, j]), j) for j in range(len(EVEN)) if big[j]]
        dd, j = min(cand); worst = max(worst, dd); remap[i] = j
        assert dd < 1e-6
    P0, Q0 = Period(siegel_act(M, TAU0)), Period(TAU0)
    v0, u0 = P0.canon_all(FIRST), Q0.canon_all(EVEN)
    s0 = np.sqrt(complex(detfun(TAU0)))
    kappa = np.array([v0[i]/(s0*u0[remap[i]]) for i in range(16)])
    return remap, kappa, worst

def compose_word(w, m, tau):
    """stepwise closed-form prediction of theta[m](0|gamma.tau)/theta[gamma.m](0|tau),
    gamma = product of the word (word[0] acts first on tau).  Returns (ratio_pred, mu_final).
    All det square roots = principal at the intermediate periods."""
    Ms = [GEN[g][1] for g in w]
    # period before g_i acts: pers[i] = (g_{i-1} ... g_0).tau
    pers = [np.asarray(tau, complex)]
    for M in Ms[:-1]:
        pers.append(siegel_act(M, pers[-1]))
    mu = m; kap = 1.0+0j; fac = 1.0+0j
    for idx in range(len(Ms)-1, -1, -1):                       # last-applied generator first
        nm, M, rule, detfun = GEN[w[idx]]
        (ea, eb), k = rule(mu)
        kap *= k
        fac *= np.sqrt(complex(detfun(pers[idx])))
        mu = (ea, eb)
    return kap*fac, mu

print("\n(c) General-kernel end-to-end (random Lagrangians):")
rng = np.random.default_rng(0)
lag_list = sorted(LAGS, key=repr)
for trial in range(3):
    L = lag_list[int(rng.integers(len(lag_list)))]
    if L == L0 or L == L1:
        continue
    w = word[L]; gamma = gam[L]
    detfun = lambda t, gamma=gamma: complex(detCD(gamma, t))
    # sample Omega until the transformed periods are series-friendly
    for seed in range(500, 560):
        Om = sample_tau(seed, lo=1.8, hi=3.2, Xhi=0.35)
        OmG = siegel_act(gamma, Om)
        if np.min(np.linalg.eigvalsh(np.imag(OmG))) > 0.12 and \
           np.min(np.linalg.eigvalsh(np.imag(OmG/2))) > 0.06:
            break
    taus = [Om, sample_tau(seed+1000, lo=1.8, hi=3.2, Xhi=0.35)]
    remap, kappa, worst = match_first(gamma, detfun, taus)
    # verify: the matched remap == composed closed-form remap; kappa-level ratios common;
    # Hadamard at gamma.Omega; composed-multiplier defect at TAU0 in mu_2
    P, PG, PGh = Period(Om), Period(OmG), Period(OmG/2)
    aG = np.array([PG.canon(FIRST[d]) for d in range(16)])
    bG = np.array([PGh.canon(FIRST[d]) for d in range(16)])
    tgt = np.array([P.canon(EVEN[remap[d]]) for d in range(16)])
    r = aG/(kappa*tgt)                                        # all = one sqrt(det) branch
    dev_T1 = np.max(np.abs(r/r[0]-1))
    dev_H = np.max(np.abs((Hm@aG)**2 - Hm@(bG*bG))/np.max(np.abs(Hm@(bG*bG))))
    # composed closed forms
    devs_remap = 0; devs_kap = 0.0; defects = []
    for d in range(16):
        rp, mu = compose_word(w, FIRST[d], TAU0)
        mu_direct = EVEN[remap[d]]
        devs_remap += (mu != mu_direct)
        Pg = Period(siegel_act(gamma, TAU0))
        r0 = Pg.canon(FIRST[d])/Period(TAU0).canon(mu_direct)
        defects.append(r0/rp)
    defects = np.array(defects)
    print("  L#%d word len %d: match %.0e | T1(kappa-level) %.0e | Hadamard %.0e | "
          "remap composed: %d/16 | kappa defect at TAU0: %s (all in mu_2: %s)"
          % (lag_list.index(L), len(w), worst, dev_T1, dev_H, devs_remap,
             " ".join("%.2f%+.2fi" % (x.real, x.imag) for x in set(np.round(defects, 9))),
             np.all(np.abs(np.abs(defects)-1) < 1e-9) and
             np.all(np.abs(defects.imag) < 1e-9)), flush=True)
