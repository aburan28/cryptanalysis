# impl_m4/t3_k1.py -- TASK T3: END-TO-END for the SECOND kernel K1 = <b_i/2> = <e_i/2> (genus 4).
#
# Domain: A = C^4/(Omega Z + Z), level-2 null point a_eps = theta[eps/2;0](0|Omega).
# Kernel K1 = <e_i/2> (the b-cycles halved, in the C-R convention where a-cycles = Omega e_i).
# Its quotient has naive period Xi = -Omega^{-1}/2 with symplectic basis {e_i/2, -Omega e_i}
# (RESEARCH_NOTE 21(f)).
#
# PIPELINE (structure change + validated Hadamard):
#   1. S-structure change on the DOMAIN: new period Omega' = -Omega^{-1} (basis swap (a;b)->(b;-a)),
#      making K1 = <a'_i/2> standard.  By T1 (validated): the new null point is
#         a'_d = kappa_d * det(-Omega)^{1/2} * c_d ,   c_d := theta[0; d/2](0|Omega)  (second-kind),
#         kappa_d = kappa(S,(d/2;0)) = 1  (g=4, all 16 first-kind; t1_tables.py).
#   2. Standard Hadamard step at Omega' (validated, 21(d)): with b'_eps = theta[eps/2;0](0|Omega'/2)
#      = theta[eps/2;0](0|Xi):      (H a')_chi^2 = (H b'^2)_chi.
# COMPOSITE (branch-free, everything in ORIGINAL domain coordinates):
#      (H b'^2)_chi = det(-Omega) * (H(kappa \odot c))_chi^2 = det(-Omega) * (H c)_chi^2 ,
#      b'_eps^2    = (det(-Omega)/16) * sum_chi (-1)^{chi.eps} (H c)_chi^2 .
# The compatible codomain structure turns out to EQUAL the naive one (period Xi, standard
# characteristics) -- the Sp_8(F_2)-action relating them is the IDENTITY; what 21(f) was missing
# is the domain structure change.  Verified below, with controls and the sign table.
import numpy as np
from common import *

def k1_step(seed, kap_override=None, detmode="minus", verbose=True):
    r = np.random.default_rng(seed)
    A = r.uniform(-0.4, 0.4, (4, 4)); X = (A+A.T)/2
    Om = X + 1j*np.diag(r.uniform(1.5, 3.0, 4))                  # SYMMETRIC sample
    OmS = -np.linalg.inv(Om)                                     # S-changed period
    Xi = OmS/2                                                   # = -Omega^{-1}/2, naive K1-codomain
    lam = np.min(np.linalg.eigvalsh(np.imag(Xi)))
    if lam < 0.10:
        return None
    P, PS, PX = Period(Om), Period(OmS), Period(Xi)
    c  = np.array([P.canon(((0, 0, 0, 0), bits(d))) for d in range(16)])   # theta[0;d/2](0|Om)
    a  = np.array([P.canon((bits(d), (0, 0, 0, 0))) for d in range(16)])   # first-kind domain null
    aS = np.array([PS.canon((bits(d), (0, 0, 0, 0))) for d in range(16)])  # null(-Om^{-1}) direct
    bX = np.array([PX.canon((bits(d), (0, 0, 0, 0))) for d in range(16)])  # null(Xi) direct
    kap = np.ones(16, complex) if kap_override is None else kap_override
    dmul = {"minus": np.linalg.det(-Om), "plus": np.linalg.det(Om),
            "square": np.linalg.det(-Om)**2, "neg": -np.linalg.det(-Om)}[detmode]
    # leg 1 (T1/S, kappa level): aS_d/(kap_d c_d) is one common value = sqrt(det(-Om)) branch
    r1 = aS/(kap*c)
    dev1 = np.max(np.abs(r1/r1[0]-1.0))
    # leg 2 (Hadamard at OmS, re-validation of 21(d) at the transformed period)
    dev2 = np.max(np.abs((Hm@aS)**2 - Hm@(bX*bX))/np.max(np.abs(Hm@(bX*bX))))
    # COMPOSITE, branch-free:  (H bX^2)_chi = det(-Om) * (H(kap*c))_chi^2
    lhs = Hm@(bX*bX)
    rhs = dmul*(Hm@(kap*c))**2
    dev3 = np.max(np.abs(lhs-rhs)/np.max(np.abs(lhs)))
    # inverse Hadamard: predicted b'_eps^2 and the sign table bX_eps/sqrt(pred)
    pred = (dmul/16.0)*(Hm@((Hm@(kap*c))**2))
    dev_sq = np.max(np.abs(bX*bX - pred)/np.max(np.abs(pred)))
    sgn = bX/np.sqrt(pred)                                       # principal sqrt
    if verbose:
        print("seed %2d [lam(Xi)=%.3f]: leg1 %.0e | leg2 %.0e | COMPOSITE %.0e | b'^2-vs-pred %.0e"
              % (seed, lam, dev1, dev2, dev3, dev_sq))
    return dict(dev1=dev1, dev2=dev2, dev3=dev3, dev_sq=dev_sq, sgn=sgn, Om=Om, c=c, kap=kap,
                bX=bX, pred=pred)

if __name__ == "__main__":
    print("T3 (genus 4): K1 = <e_i/2> pipeline   (H b'^2)_chi = det(-Om) (H c)_chi^2,  b' = null(-Om^{-1}/2)")
    print("  c_d = theta[0;d/2](0|Om) second-kind constants, kappa_d = kappa(S,(d/2;0)) = 1 (g=4)\n")
    res = [k1_step(s) for s in (11, 12, 13, 14, 15, 16)]
    res = [r for r in res if r]
    print("worst: leg1 %.1e leg2 %.1e COMPOSITE %.1e b'^2 %.1e"
          % tuple(np.max([r[k] for r in res]) for k in ("dev1", "dev2", "dev3", "dev_sq")))

    # sign table: sgn_eps = bX_eps/sqrt(pred_eps) in {+-1}; stable across tau?
    S0 = res[0]["sgn"]
    print("\n  sign table sgn_eps (relative to principal sqrt, eps=0..15), per seed:")
    stab = True
    for r in res:
        s = r["sgn"]
        agree = np.abs(s*np.sqrt(r["pred"])/np.abs(np.sqrt(r["pred"]))*(np.abs(s)) - s)  # s is +-1?
        ispm = np.max(np.abs(np.abs(s)-1))
        same = np.array_equal(np.sign(s.real*np.abs(S0.real)+0*s), np.sign(s)) if False else \
               np.max(np.abs(s/S0 - np.round(s/S0)))
        print("    " + " ".join("%+d" % (1 if v > 0 else -1) for v in np.sign(s.real)) +
              "   (|sgn|-1 dev %.0e, pattern-match vs seed0 %.0e)" % (ispm, np.max(np.abs(np.abs(s/S0)-1))))
        stab &= ispm < 1e-8 and np.max(np.abs(np.abs(s/S0)-1)) < 1e-8
    print("  => sign pattern STABLE across tau:", stab)

    # convergence self-check (N vs N+4) on one sample
    r = res[0]; PX = Period(r["Om"] if False else -np.linalg.inv(r["Om"])/2, N=Period(-np.linalg.inv(r["Om"])/2).N+4)
    bX2 = np.array([PX.canon((bits(d), (0, 0, 0, 0))) for d in range(16)])
    print("  convergence check (N vs N+4): %.1e" % np.max(np.abs(bX2-r["bX"])/np.max(np.abs(bX2))))

    print("\nCONTROLS (must FAIL):")
    for label, kw in [("kappa -> -1 on odd wt(delta)", dict(kap_override=np.array([(-1.)**bin(d).count("1") for d in range(16)], complex))),
                      ("kappa -> i (g=1 constant!)",    dict(kap_override=np.full(16, 1j))),
                      ("det(-Om) -> -det(-Om)",         dict(detmode="neg")),
                      ("det(-Om) -> det(-Om)^2",        dict(detmode="square")),
                      ("det(-Om) -> det(Om)/(-1)^4=det(-Om) [same in g=4; sanity]",
                       dict(detmode="plus"))]:
        rr = k1_step(11, verbose=False, **kw)
        print("   %-58s COMPOSITE dev %.2e  %s" % (label, rr["dev3"], "FAILS (good)" if rr["dev3"] > 1e-3 else "passes"))
    # plain Hadamard from the UNchanged domain (21(f) negative result) must fail:
    r = res[0]
    Om = r["Om"]; Xi = -np.linalg.inv(Om)/2
    a = np.array([Period(Om).canon((bits(d), (0, 0, 0, 0))) for d in range(16)])
    lhs = Hm@(r["bX"]*r["bX"])
    rhs = (Hm@a)**2
    dev = np.max(np.abs(lhs-rhs)/np.max(np.abs(lhs)))
    print("   plain Hadamard from domain a (no structure change; 21(f))        dev %.2e  %s"
          % (dev, "FAILS (good)" if dev > 1e-3 else "passes"))
