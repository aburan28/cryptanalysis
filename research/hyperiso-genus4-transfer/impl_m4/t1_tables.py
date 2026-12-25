# impl_m4/t1_tables.py  --  TASK T1
# Classical theta transformation for the null point, gamma in Sp_8(Z), genus 4:
#     theta[m](0|gamma.tau) = kappa(gamma,m) * det(C tau + D)^{1/2} * theta[gamma.m](0|tau)
# (i)   empirically determine the remapping m -> gamma.m and the multipliers kappa (8th roots)
#       by matching on two taus (branch-free, through r^2/det);
# (ii)  verify on fresh taus (branch-free) and at the base tau0 (kappa-level, pinned);
# (iii) verify the closed-form rules derived in RESULTS.md Sec. 2;
# (iv)  controls: wrong tables must FAIL.
import numpy as np
from common import *

# ---------------- empirical determination ----------------
def match(M, detfun, taus, chars=EVEN, tol=1e-6):
    """detfun: tau -> det(C tau + D) (complex).  Returns (remap, kappa 8th roots pinned at TAU0,
    worst match deviation, diagnostics).  Matching on the branch-free tau-independent w = r^2/det."""
    T = [Period(siegel_act(M, t)) for t in taus]
    S = [Period(t) for t in taus]
    Tv = [P.canon_all(chars) for P in T]; Sv = [P.canon_all(chars) for P in S]
    W = []
    for k in range(2):
        d = complex(detfun(taus[k]))
        R = np.outer(Tv[k], 1.0/Sv[k])
        W.append(R*R/d)
    big = np.abs(Sv[0]) > 1e-7*np.max(np.abs(Sv[0]))
    remap = {}; worst = 0.0
    for i in range(len(chars)):
        cand = [(abs(W[0][i, j]-W[1][i, j])/abs(W[0][i, j]), j) for j in range(len(chars)) if big[j]]
        d, j = min(cand)
        worst = max(worst, d); remap[i] = j
        assert d < tol, "matching failed (m=%s, best dev %.2e)" % (chars[i], d)
    # pin kappa at TAU0 (branch: principal sqrt of det(C TAU0 + D))
    P0, Q0 = Period(siegel_act(M, TAU0)), Period(TAU0)
    v0, u0 = P0.canon_all(chars), Q0.canon_all(chars)
    s0 = np.sqrt(complex(detfun(TAU0)))
    ok = np.abs(u0) > 1e-7*np.max(np.abs(u0))
    kappa = np.array([v0[i]/(s0*u0[remap[i]]) if ok[remap[i]] else np.nan for i in range(len(chars))])
    return remap, kappa, worst, (W, Tv, Sv)

def verify_fresh(M, detfun, taus, remap, kappa, chars=EVEN):
    """branch-free: r(tau)^2 == kappa^2 * det(C tau + D) for all m;
    kappa-level relative: r/kappa is one common value (the sqrt branch) per tau."""
    out = []
    for t in taus:
        P, Q = Period(siegel_act(M, t)), Period(t)
        v, u = P.canon_all(chars), Q.canon_all(chars)
        ok = np.abs(u) > 1e-7*np.max(np.abs(u))
        idx = [i for i in range(len(chars)) if ok[i] and ok[remap[i]] and not np.isnan(kappa[i])]
        r = np.array([v[i]/u[remap[i]] for i in idx])
        kk = kappa[idx]
        d = complex(detfun(t))
        dev_sq = np.max(np.abs(r*r - kk*kk*d)/np.abs(kk*kk*d))
        br = r/kk
        dev_rel = np.max(np.abs(br/br[0] - 1.0))
        out.append((dev_sq, dev_rel, len(idx)))
    return out

# ---------------- closed-form rules (derived independently; TESTED here) ----------------
def cf_TB(B):
    B = np.asarray(B, float)
    def rule(m):
        a = np.array(m[0], float)/2; b = np.array(m[1], float)/2
        bl = b + B @ a + np.diag(B)/2                      # lifted target b-part
        ea, eb, sign = canon_of(a, bl)                     # theta[a;bl] = sign*theta_canon
        kap = np.exp(-1j*np.pi*(a @ (B @ a)) - 2j*np.pi*(a @ (np.diag(B)/2)))
        return (ea, eb), kap*sign                          # kappa vs CANONICAL target
    return rule
def cf_S():
    def rule(m):
        a = np.array(m[0], float)/2; b = np.array(m[1], float)/2
        ea, eb, sign = canon_of(b, -a)                     # S.m = (b;-a); theta[b;-a] = sign*canon
        return (ea, eb), sign*np.exp(-2j*np.pi*(a @ b))    # kappa = C_S * e^{-2 pi i a.b} (C_S fitted)
    return rule
def cf_D(L):
    L = np.asarray(L, float); Li = np.linalg.inv(L)
    def rule(m):
        a = np.array(m[0], float)/2; b = np.array(m[1], float)/2
        ea, eb, sign = canon_of(L.T @ a, Li @ b)           # exact: theta[a;b](0|L tau L^t)=theta[L^t a;L^-1 b]
        return (ea, eb), sign
    return rule

def check_cf(M, detfun, rule, remap, kappa, chars=EVEN, C=1.0):
    """verify closed form at the base point: kappa_pred = C * kappa_cf * sqrt(det(TAU0)) == kappa_emp
    for ALL characteristics; returns (kappa_pred array, per-m relative deviation array or None)."""
    idx = {m: i for i, m in enumerate(chars)}
    P0, Q0 = Period(siegel_act(M, TAU0)), Period(TAU0)
    v0, u0 = P0.canon_all(chars), Q0.canon_all(chars)
    s0 = np.sqrt(complex(detfun(TAU0)))
    kaps = []
    for i, m in enumerate(chars):
        (ea, eb), kap = rule(m)
        j = idx[(ea, eb)]
        if j != remap[i]:
            return None, "REMAP MISMATCH at m=%s: cf->%s emp->%s" % (m, (ea, eb), chars[remap[i]])
        kaps.append(kap)
    kaps = np.array(kaps)
    kap_tot = C*kaps                      # predicted KAPPA (kappa-level; C absorbs the sqrt branch at TAU0)
    devs = np.abs(kappa - kap_tot)/np.abs(kap_tot)
    return kap_tot, devs

def verify_raw(M, detfun, taus, remap, kap_pred, chars=EVEN):
    """For CONSTANT det (T_B: det=1; D_L: det=1/det(L)): the raw ratio r(tau) = C*kappa_cf itself is
    tau-independent -- verify directly, no sqrt branch anywhere."""
    devs = []
    for t in taus + [TAU0]:
        P, Q = Period(siegel_act(M, t)), Period(t)
        v, u = P.canon_all(chars), Q.canon_all(chars)
        ok = np.abs(u) > 1e-7*np.max(np.abs(u))
        idx = [i for i in range(len(chars)) if ok[i] and ok[remap[i]]]
        r = np.array([v[i]/u[remap[i]] for i in idx])
        devs.append(np.max(np.abs(r - kap_pred[idx])/np.abs(kap_pred[idx])))
    return max(devs)

def fit_C(M, detfun, rule, remap, kappa, chars=EVEN):
    """fit the overall constant C (for S) from the median of kappa/kappa_cf, then report the spread."""
    kap_pred, _ = check_cf(M, detfun, rule, remap, kappa, chars, C=1.0)
    ks = kap_pred                                              # = kappa_cf (kappa-level)
    ok = ~np.isnan(kappa) & (np.abs(ks) > 1e-8)
    q = kappa[ok]/ks[ok]
    C = np.exp(1j*np.angle(np.median(q))) if len(q) else 1
    return C, np.max(np.abs(q/C - 1))

# ---------------- generator list ----------------
B_diag  = np.diag([1, 0, 0, 0])
B_e12   = np.zeros((4, 4), int); B_e12[0, 1] = B_e12[1, 0] = 1
B_mix   = np.array([[2, 1, 0, -1], [1, 0, 1, 0], [0, 1, -1, 2], [-1, 0, 2, 1]], int)
B_g24   = 2*(np.array([[0, 1, 1, 0], [1, 0, 0, 0], [1, 0, 0, 1], [0, 0, 1, 0]], int))  # even, diag=0 mod 4
L_swap  = np.eye(4, dtype=int)[[1, 0, 2, 3]]
L_mdet  = np.diag([1, 1, 1, -1])
L_shear = np.eye(4, dtype=int); L_shear[0, 1] = 1
L_mix   = np.array([[1, 1, 0, 0], [0, 1, 0, 0], [0, 0, 0, 1], [0, 0, 1, 1]], int)

GENS = [
    ("S = [[0,I],[-I,0]]",   SpS(),       cf_S(),        lambda t: complex(np.linalg.det(-t))),
    ("T_{diag(1,0,0,0)}",    SpT(B_diag), cf_TB(B_diag), lambda t: 1+0j),
    ("T_{E12+E21}",          SpT(B_e12),  cf_TB(B_e12),  lambda t: 1+0j),
    ("T_{Bmix}",             SpT(B_mix),  cf_TB(B_mix),  lambda t: 1+0j),
    ("T_{B(gamma(2,4))}",    SpT(B_g24),  cf_TB(B_g24),  lambda t: 1+0j),
    ("D_{swap01}",           SpD(L_swap), cf_D(L_swap),  lambda t: complex(1.0/np.linalg.det(L_swap))),
    ("D_{diag(1,1,1,-1)}",   SpD(L_mdet), cf_D(L_mdet),  lambda t: complex(1.0/np.linalg.det(L_mdet))),
    ("D_{shear}",            SpD(L_shear), cf_D(L_shear), lambda t: complex(1.0/np.linalg.det(L_shear))),
    ("D_{Lmix}",             SpD(L_mix),  cf_D(L_mix),   lambda t: complex(1.0/np.linalg.det(L_mix))),
]

if __name__ == "__main__":
    # sanity: no even constant vanishes at TAU0 (else pinning is 0/0)
    _u0 = Period(TAU0).canon_all(EVEN)
    assert np.min(np.abs(_u0)) > 1e-4*np.max(np.abs(_u0)), "bad base point TAU0"
    print("T1: classical theta-constant transformation, genus 4, 136 even characteristics")
    print("    theta[m](0|gamma.tau) = kappa(gamma,m) det(C tau+D)^{1/2} theta[gamma.m](0|tau)\n")
    for name, M, rule, detfun in GENS:
        taus = [sample_tau(101), sample_tau(202)]
        fresh = [sample_tau(303), sample_tau(404)]
        remap, kappa, worst, _ = match(M, detfun, taus)
        assert sorted(remap.values()) == list(range(len(EVEN))), "remap not a bijection"
        d8 = max(mu8_dev(k) for k in kappa if not np.isnan(k))
        vf = verify_fresh(M, detfun, fresh, remap, kappa)
        kap_pred, dev = check_cf(M, detfun, rule, remap, kappa)
        if dev is not None and name.startswith("S"):
            C, spread = fit_C(M, detfun, rule, remap, kappa)
            kap_pred, dev = check_cf(M, detfun, rule, remap, kappa, C=C)
        else:
            C, spread = 1.0, 0.0
        if dev is None:
            print("%-22s match %.0e | kappa^8=1 %.0e | fresh dev2/devrel: %s | cf: %s"
                  % (name, worst, d8, " ".join("%.0e/%.0e" % (v[0], v[1]) for v in vf), dev))
            continue
        devmax = np.nanmax(dev) if dev is not None else np.inf
        # constant det: ALSO verify the raw ratio (fully branch-free)
        if abs(complex(detfun(taus[0])) - complex(detfun(TAU0))) < 1e-12 and abs(complex(detfun(taus[0]))) < 1e9:
            raw_dev = verify_raw(M, detfun, fresh + taus, remap, kap_pred)
        else:
            raw_dev = float('nan')
        print("%-22s match %.0e | kappa^8=1 %.0e | fresh dev2/devrel: %s | cf dev %.0e (C=%.4f%+.4fi, spread %.0e) | raw-ratio dev %.0e"
              % (name, worst, d8, " ".join("%.0e/%.0e" % (v[0], v[1]) for v in vf),
                 devmax, C.real, C.imag, spread, raw_dev))
        if name.startswith("S"):
            fi = {m: i for i, m in enumerate(EVEN)}
            kf = [kappa[fi[m]] for m in FIRST]
            print("   kappa(S, first-kind m_delta), delta=0..15 (units of pi/4):",
                  " ".join("%.0f" % round(np.angle(k)*4/np.pi) for k in kf))
            ang = [round(np.angle(k)*4/np.pi) for k in kappa if not np.isnan(k)]
            from collections import Counter
            print("   kappa(S) value histogram over 136 even m (k*pi/4 -> count):", dict(sorted(Counter(ang).items())))
    # ---------------- controls ----------------
    print("\nCONTROLS (wrong tables must FAIL):")
    name, M, rule, detfun = GENS[0]
    remap, kappa, _, _ = match(M, detfun, [sample_tau(101), sample_tau(202)])
    # NOTE: kappa(S,.) = +-1 so the branch-free square check cannot see sign errors; the
    # kappa-LEVEL relative check (r/kappa common across m) is the discriminator.
    for label, kap_bad in [("kappa -> i*kappa (wrong phase)", 1j*kappa),
                           ("kappa -> -kappa on 2a.b odd (pattern removed)", np.ones(len(EVEN), complex))]:
        v = verify_fresh(M, detfun, [sample_tau(555)], remap, kap_bad)
        tag = "FAILS (good)" if (v[0][0] > 1e-3 or v[0][1] > 1e-3) else "??"
        print("   S: %-46s fresh dev2 %.0e dev_rel %.0e  %s" % (label, v[0][0], v[0][1], tag))
    B = B_mix; M2, df2 = SpT(B), (lambda t: 1+0j)
    remap2, kappa2, _, _ = match(M2, df2, [sample_tau(101), sample_tau(202)])
    def rule_bad(m):
        a = np.array(m[0], float)/2; b = np.array(m[1], float)/2
        bl = b + np.asarray(B, float) @ a                       # MISSING diag(B)/2 correction
        ea, eb, sign = canon_of(a, bl)
        kap = np.exp(-1j*np.pi*(a @ (np.asarray(B, float) @ a)) - 2j*np.pi*(a @ (np.diag(B)/2)))
        return (ea, eb), kap*sign
    res, dev_bad = check_cf(M2, df2, rule_bad, remap2, kappa2)
    if res is None:
        print("   T_{Bmix}: remap without diag(B)/2: %s (FAILS: good)" % dev_bad)
    else:
        print("   T_{Bmix}: remap without diag(B)/2: %d/136 kappa mismatch (FAILS: %s)"
              % (int(np.nansum(dev_bad > 1e-6)), int(np.nansum(dev_bad > 1e-6)) > 0))
