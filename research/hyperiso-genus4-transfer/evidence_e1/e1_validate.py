# e1_validate.py -- validation of the point-counting pipeline (run with: sage -python e1_validate.py)
#  V1: the prescribed F_3 instance (hyperelliptic H and non-hyperelliptic C must both give x^8 - x^5 - 2x^4 - 3x^3 + 81)
#  V2: random curves over F_5, F_7: numpy ruling counts vs Sage root finding vs brute-force P^3 enumeration,
#      Weil-polynomial consistency, and direct counts for i = 5..8 vs the Weil prediction.
import sys, time, json, numpy as np
from sage.all import GF, PolynomialRing, ZZ, QQ
from e1_lib import *
from e1_curves import *

LOG = open('validate.out', 'w')
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); LOG.write(s + '\n'); LOG.flush()

TSV = '/Volumes/SSD990/llm/tmp/opencode/hyperiso/avfq_smallq.tsv'
T0 = time.time()

# ------------------------------------------------------------------ V1: F_3 instance
P("=== V1: prescribed instance over F_3 ===")
q = 3
fco = [1, 0, 0, 0, 2, 1, 2, 0, 2, 1]            # y^2 = x^9 + 2x^8 + 2x^6 + x^5 + 2x^4 + 1
Ct3 = {(0, 3, 0, 0): 2, (0, 2, 1, 0): 1, (1, 0, 2, 0): 1, (0, 0, 3, 0): 2, (2, 0, 0, 1): 1, (0, 2, 0, 1): 2, (0, 1, 1, 1): 2}
cv3 = Curves(q)
C3 = cv3.cubic(Ct3)
P("[V1] C(0,0,1,0) =", C3(0, 0, 1, 0), "| smooth complete intersection:", cv3.is_smooth_on_cone(C3))
f3 = cv3.R1(fco); P("[V1] f =", f3, "| squarefree:", f3.gcd(f3.derivative()).degree() == 0)
cH, cC = [], []
for i in range(1, 5):
    tf = TabField(q, i)
    h = count_hyperelliptic(tf, fco); c = count_trigonal(tf, Ct3)
    cH.append(h); cC.append(c)
    P("[V1] i=%d  Q=%d  numpy: #H=%d #C=%d | Sage: #H=%d  #C(rulings)=%d  #C(P^3 brute force)=%d" % (
        i, q ** i, h, c, sage_hyp_count(GF(q ** i, 'a'), f3.change_ring(GF(q ** i, 'a'))),
        sage_ruling_count(GF(q ** i, 'a'), Ct3), direct_projective_count(GF(q ** i, 'a'), Ct3)))
eH = weil_from_counts(q, cH); eC = weil_from_counts(q, cC)
P("[V1] e(H) =", eH, " e(C) =", eC)
P("[V1] Weil(H) =", weil_poly_sage(q, eH), "| Weil(C) =", weil_poly_sage(q, eC))
target = PolynomialRing(ZZ, 'x')([81, 0, 0, -3, -2, -1, 0, 0, 1])
P("[V1] target x^8 - x^5 - 2x^4 - 3x^3 + 81 : H match =", weil_poly_sage(q, eH) == target, "| C match =", weil_poly_sage(q, eC) == target)
e1_, e2_, e3_, e4_ = eC
prompt_form = [1, -e1_, e2_, -e3_, e4_, -q * e4_, q * q * e3_, -q ** 3 * e2_, q ** 4]
P("[V1] NOTE: the polynomial form written in the task (x^8 - e1 x^7 + e2 x^6 - e3 x^5 + e4 x^4 - q e4 x^3 + q^2 e3 x^2 - q^3 e2 x + q^4)")
P("      gives, for these e's,", PolynomialRing(ZZ, 'x')(prompt_form[::-1]), "-- which is NOT the target;")
P("      the form used here (x^8 - e1 x^7 + e2 x^6 - e3 x^5 + e4 x^4 - q e3 x^3 + q^2 e2 x^2 - q^3 e1 x + q^4) is the one")
P("      satisfying the functional equation a_k = q^(4-k) a_(8-k) and it reproduces the target.  (Task text has an index shift.)")
P("[V1] Weil checks H:", weil_checks(q, eH), " C:", weil_checks(q, eC))
for i in range(5, 9):
    tf = TabField(q, i)
    h = count_hyperelliptic(tf, fco); c = count_trigonal(tf, Ct3)
    ph, pc = weil_predicted_counts(q, eH, [i])[0], weil_predicted_counts(q, eC, [i])[0]
    P("[V1] i=%d  numpy direct #H=%d (Weil predicts %d, %s)  #C=%d (Weil predicts %d, %s)" % (
        i, h, ph, "OK" if h == ph else "MISMATCH", c, pc, "OK" if c == pc else "MISMATCH"))
P("[V1] #H(F_{3^i}) i=1..8 from numpy:", cH + [count_hyperelliptic(TabField(q, i), fco) for i in range(5, 9)], "(research note lists 4, 10, 25, 74, 229, 727, 2174, 7170)")

# ------------------------------------------------------------------ V2: random curves over F_5, F_7
for q in (5, 7):
    P("=== V2: q = %d ===" % q)
    cv = Curves(q); rng = np.random.default_rng(1000 + q)
    lmf = {}
    if q == 5:
        rows = load_lmfdb_g4(TSV, q)
        lmf = {r['e']: r for r in rows}
        P("[V2] LMFDB (g=4,q=5): %d isogeny classes loaded; functional equation verified on all rows" % len(rows))
    else:
        P("[V2] LMFDB (g=4,q=7): no rows in avfq_smallq.tsv (g=4 exists only for q in {2,3,4,5}) -- no external reference")
    tfs = {i: TabField(q, i) for i in range(1, 5)}
    # --- trigonal (cone) curves
    n_sing = 0; curves_T = []; tries = 0
    while len(curves_T) < 3:
        C, co = cv.random_cubic(rng); tries += 1
        if cv.is_smooth_on_cone(C): curves_T.append((C, co))
        else: n_sing += 1
    P("[V2] trigonal: %d random cubics drawn, %d singular (rejected), %d smooth kept" % (tries, n_sing, len(curves_T)))
    for idx, (C, co) in enumerate(curves_T):
        Ct = Curves.terms(co)
        counts = [count_trigonal(tfs[i], Ct) for i in range(1, 5)]
        e = weil_from_counts(q, counts); chk = weil_checks(q, e)
        t0 = time.time()
        ref_proj = [direct_projective_count(GF(q ** i, 'a'), Ct) for i in range(1, 3)]
        ref_rul = [sage_ruling_count(GF(q ** i, 'a'), Ct) for i in range(1, 5)]
        P("[V2] T%d counts i=1..4 numpy=%s | Sage roots=%s | P^3 brute force i=1,2=%s  (%.1fs)  %s" % (
            idx, counts, ref_rul, ref_proj, time.time() - t0,
            "AGREE" if counts == ref_rul and counts[:2] == ref_proj else "DISAGREE"))
        P("[V2] T%d e=%s Weil=%s checks=%s LMFDB=%s" % (idx, e, weil_poly_sage(q, e), chk,
                                                         lmf.get(e, {}).get('label', 'n/a') if lmf else 'n/a'))
        for i in (5, 6, 7, 8):
            if q == 7 and i >= 7 and idx >= 1:
                continue
            tf = TabField(q, i); t0 = time.time(); c = count_trigonal(tf, Ct); dt = time.time() - t0
            pred = weil_predicted_counts(q, e, [i])[0]
            P("[V2] T%d i=%d Q=%d direct=%d Weil-predicted=%d %s (%.1fs)" % (idx, i, q ** i, c, pred, "OK" if c == pred else "MISMATCH", dt))
    # --- hyperelliptic curves
    for idx in range(3):
        f, co, _ = cv.random_hyp(rng)
        counts = [count_hyperelliptic(tfs[i], co) for i in range(1, 5)]
        e = weil_from_counts(q, counts); chk = weil_checks(q, e)
        ref = [sage_hyp_count(GF(q ** i, 'a'), f.change_ring(GF(q ** i, 'a'))) for i in (1, 2, 3)]
        P("[V2] H%d counts i=1..4 numpy=%s | Sage i=1..3=%s %s" % (idx, counts, ref, "AGREE" if counts[:3] == ref else "DISAGREE"))
        P("[V2] H%d e=%s Weil=%s checks=%s LMFDB=%s" % (idx, e, weil_poly_sage(q, e), chk,
                                                       lmf.get(e, {}).get('label', 'n/a') if lmf else 'n/a'))
        if idx < (2 if q == 5 else 1):
            for i in (5, 6, 7, 8):
                tf = TabField(q, i); t0 = time.time(); c = count_hyperelliptic(tf, co); dt = time.time() - t0
                pred = weil_predicted_counts(q, e, [i])[0]
                P("[V2] H%d i=%d Q=%d direct=%d Weil-predicted=%d %s (%.1fs)" % (idx, i, q ** i, c, pred, "OK" if c == pred else "MISMATCH", dt))
P("total validation time %.1fs" % (time.time() - T0))
LOG.close()
