# e1_validate_smooth.py -- validation of the supplementary smooth-quadric ((3,3) on P^1 x P^1) counting.
import time, numpy as np
from sage.all import GF, PolynomialRing, ZZ
from e1_lib import *
from e1_curves import *
LOG = open('validate_smooth.out', 'w')
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); LOG.write(s + '\n'); LOG.flush()
def sage_ruling_count_smooth(K, Cterms):
    Rm = PolynomialRing(K, 'mu'); mu = Rm.gen(); one = K(1); zero = K(0)
    def ruling(u, v):
        g = Rm(0)
        for (j, k, n, l), c in Cterms.items():
            g += K(c) * (u * mu) ** j * (v * one) ** k * (v * mu) ** n * (u * one) ** l   # (x,y,z,t) = (u s, v t, v s, u t), s = mu, t = 1
        if g == 0: raise RuntimeError("vanishing ruling polynomial")
        A3 = g[3] if g.degree() >= 3 else zero
        return len(g.roots(multiplicities=False)) + (1 if A3 == 0 else 0)
    return sum(ruling(u, one) for u in K) + ruling(one, zero)
TSV = '/Volumes/SSD990/llm/tmp/opencode/hyperiso/avfq_smallq.tsv'
for q in (5, 7):
    cv = Curves(q); rng = np.random.default_rng(5000 + q)
    lmf = {r['e']: r['label'] for r in load_lmfdb_g4(TSV, q)} if q == 5 else {}
    tfs = {i: TabField(q, i) for i in range(1, 5)}
    kept = []; nsing = 0
    while len(kept) < 2:
        C, co = cv.random_cubic_free(rng)
        if cv.is_smooth_on_smooth_quadric(C): kept.append(co)
        else: nsing += 1
    P("[VS] q=%d: %d random cubics drawn, %d singular on the smooth quadric" % (q, len(kept) + nsing, nsing))
    for idx, co in enumerate(kept):
        Ct = Curves.terms(co)
        cnt = [count_quadric_cubic(tfs[i], Ct, SUB_SMOOTH) for i in range(1, 5)]
        e = weil_from_counts(q, cnt); chk = weil_checks(q, e)
        ref_proj = [direct_projective_count_Q(GF(q ** i, 'a'), Ct, 'xy-zt') for i in range(1, 3)]
        ref_rul = [sage_ruling_count_smooth(GF(q ** i, 'a'), Ct) for i in range(1, 5)]
        P("[VS] S%d counts i=1..4 numpy=%s | Sage roots (Segre rulings)=%s | P^3 brute force i=1,2=%s %s" % (
            idx, cnt, ref_rul, ref_proj, "AGREE" if cnt == ref_rul and cnt[:2] == ref_proj else "DISAGREE"))
        P("[VS] S%d e=%s Weil=%s checks=%s LMFDB=%s" % (idx, e, weil_poly_sage(q, e), chk, lmf.get(e, 'n/a') if lmf else 'n/a'))
        if idx == 0:
            for i in (5, 6, 7, 8):
                tf = TabField(q, i); t0 = time.time(); c = count_quadric_cubic(tf, Ct, SUB_SMOOTH); dt = time.time() - t0
                pred = weil_predicted_counts(q, e, [i])[0]
                P("[VS] S%d i=%d Q=%d direct=%d Weil-predicted=%d %s (%.1fs)" % (idx, i, q ** i, c, pred, "OK" if c == pred else "MISMATCH", dt))
LOG.close()
