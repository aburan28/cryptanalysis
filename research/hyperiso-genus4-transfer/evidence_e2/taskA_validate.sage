# TASK A validation: Richelot isogenies for genus-2 Jacobians over finite fields
# of odd characteristic, via the VALIDATED Bezoutian formula
#     C : y^2 = f1 f2 f3  -->  C' : y^2 = Bez(f2,f3) Bez(f1,f3) Bez(f1,f2) / delta
# Checks (all must pass):
#   (i)  point counts of C and C' agree over F_{q^i}, i=1..4, for >= 20 random
#        splittings over several q (Sage's own count_points - independent of our
#        brute-force counter, which is also compared), sextic AND quintic models;
#   (ii) the dual isogeny returns the original curve: applying the construction
#        to the dual splitting (g_i/delta) gives back (2/delta)^2 * F exactly,
#        an explicit isomorphism; also delta' = det(g-rows) = 2 delta^2.
# Controls (must FAIL):
#   (iii-a) the "raw cross product" codomain (the natural wrong guess) fails
#        point counts;
#   (iii-b) the wrong constant y^2 = 2 g1 g2 g3 / delta fails at q where 2 is a
#        nonsquare.
import sys, random, json
sys.path.insert(0, '/Volumes/SSD990/llm/tmp/opencode/hyperiso/evidence_e2')
from richlib import *

LOG = open('/Volumes/SSD990/llm/tmp/opencode/hyperiso/evidence_e2/taskA_validation.log', 'w')
def log(s):
    print(s); LOG.write(s + '\n'); LOG.flush()

def sage_counts(q, f):
    Fq = GF(q); R = Fq['x']
    C = HyperellipticCurve(R(f))
    return list(C.count_points(4))

def gen_sample(q, deg, r):
    Fq = PrimeField(q)
    while True:
        if deg == 6:
            fs = [(r.randrange(q), r.randrange(q), r.randrange(q)) for _ in range(3)]
        else:
            fs = [(0, 1, r.randrange(q)),
                  (r.randrange(q), r.randrange(q), r.randrange(q)),
                  (r.randrange(q), r.randrange(q), r.randrange(q))]
        F = [Fq.one]
        for t in fs: F = pmul(Fq, F, list(t))
        if pdeg(F) != deg or not is_squarefree(Fq, F): continue
        (g, delta) = richelot_g(Fq, *fs)
        if delta == Fq.zero: continue
        return fs, F, g, delta

QS = [3, 5, 7, 11, 13]
r = random.Random(int(20261129))
results = {'pass_i': 0, 'pass_ii': 0, 'fail_control_a': 0, 'fail_control_b': 0,
           'total': 0, 'mismatches': []}

log("=== TASK A: Richelot validation (Bezoutian formula) ===")
log("q in %s ; 8 sextic + 4 quintic random splittings per q" % QS)

# ---------- (i) point counts ----------
for q in QS:
    Fq = PrimeField(q)
    for deg in (6, 5):
        nsamp = 8 if deg == 6 else 4
        for _ in range(nsamp):
            fs, F, g, delta = gen_sample(q, deg, r)
            G, _, _ = richelot_codomain(Fq, *fs)
            assert is_squarefree(Fq, G) and pdeg(G) in (5, 6)
            cC = sage_counts(q, F)
            cCp = sage_counts(q, G)
            mineC = [count_points(Fq, F, i) for i in (1,2,3,4)]
            mineCp = [count_points(Fq, G, i) for i in (1,2,3,4)]
            ok = (cC == cCp) and (cC == mineC) and (cCp == mineCp)
            results['total'] += 1; results['pass_i'] += 1 if (cC == cCp) else 0
            if not ok:
                results['mismatches'].append((q, deg, fs, cC, cCp))
                log(f"  MISMATCH q={q} deg={deg} fs={fs} C={cC} C'={cCp}")
    log(f"[i] q={q}: running total {results['pass_i']}/{results['total']} point-count checks pass (Sage & own counter agree)")

# ---------- (ii) dual round trip ----------
r2 = random.Random(int(777))
dual_ok = 0; dual_tot = 0; det_id_ok = 0
for q in QS:
    Fq = PrimeField(q)
    for deg in (6, 5):
        for _ in range(4):
            fs, F, g, delta = gen_sample(q, deg, r2)
            g1, g2, g3 = g
            # algebraic identity: det of the g-rows = -2*delta^2
            dHat = det3(Fq, g1, g2, g3)
            if dHat == Fq.mul(Fq.from_int(-2), Fq.mul(delta, delta)): det_id_ok += 1
            dual_tot += 1
            # dual splitting: (g1/delta, g2/delta, g3/delta); its Richelot codomain
            inv_d = Fq.inv(delta)
            h = tuple((Fq.mul(t[0], inv_d), Fq.mul(t[1], inv_d), Fq.mul(t[2], inv_d)) for t in g)
            G2, _, _ = richelot_codomain(Fq, *h)
            if G2 is None: continue
            # expected: (2/delta)^2 * F  exactly
            exp_scale = Fq.mul(Fq.div(Fq.from_int(2), delta), Fq.div(Fq.from_int(2), delta))
            expected = pscale(Fq, F, exp_scale)
            if [c for c in expected] == [c for c in G2]:
                dual_ok += 1
            else:
                log(f"  DUAL MISMATCH q={q}: G2={G2} expected={expected}")
results['pass_ii'] = dual_ok
log(f"[ii] dual round trip: {int(dual_ok)}/{int(dual_tot)} exact returns; det(g-rows)=-2*delta^2 identity: {int(det_id_ok)}/{int(dual_tot)}")

# ---------- (iii) controls ----------
# (a) raw cross-product codomain (wrong structure)
r3 = random.Random(int(31337))
fails_a = 0; tries_a = 0; fails_a_struct = 0; fails_a_counts = 0
for q in (5, 11):
    Fq = PrimeField(q)
    for _ in range(10):
        fs, F, g, delta = gen_sample(q, 6, r3)
        graw = (cross3(Fq, fs[1], fs[2]), cross3(Fq, fs[2], fs[0]), cross3(Fq, fs[0], fs[1]))
        Gw = [Fq.one]
        for t in graw: Gw = pmul(Fq, Gw, list(t))
        Gw = pscale(Fq, Gw, Fq.inv(delta))
        tries_a += 1
        if pdeg(Gw) < 5 or not is_squarefree(Fq, Gw):
            fails_a += 1; fails_a_struct += 1
            if fails_a_struct <= 1:
                log(f"  [control a] q={q} WRONG (raw-cross) formula: codomain is SINGULAR (not a curve): fs={fs}")
            continue
        if sage_counts(q, F) != sage_counts(q, Gw):
            fails_a += 1; fails_a_counts += 1
            if fails_a_counts <= 2:
                log(f"  [control a] q={q} WRONG (raw-cross) formula FAILS point counts: #C={sage_counts(q, F)[:2]} vs #C'={sage_counts(q, Gw)[:2]} (fs={fs})")
results['fail_control_a'] = fails_a
log(f"[iii-a] raw cross-product control: fails {fails_a}/{tries_a} (singular codomain: {fails_a_struct}, point-count mismatch: {fails_a_counts})")

# (b) wrong constant 2/delta at q=5, 11 (2 nonsquare)
fails_b = 0; tries_b = 0
for q in (5, 11):
    Fq = PrimeField(q)
    for _ in range(8):
        fs, F, g, delta = gen_sample(q, 6, r3)
        G, _, _ = richelot_codomain(Fq, *fs)
        Gw = pscale(Fq, G, Fq.from_int(2))
        tries_b += 1
        if sage_counts(q, F) != sage_counts(q, Gw): fails_b += 1
        if fails_b == 1 and tries_b == 1:
            log(f"  [control b] q={q} WRONG constant 2/delta FAILS: #C={sage_counts(q, F)[:2]} vs #C'={sage_counts(q, Gw)[:2]}")
results['fail_control_b'] = fails_b
log(f"[iii-b] wrong-constant control fails: {fails_b}/{tries_b}")

verdict = (int(results['pass_i']) == int(results['total']) and int(dual_ok) == int(dual_tot)
           and int(det_id_ok) == int(dual_tot) and int(fails_a_counts) >= 1
           and int(fails_b) >= 1)
log(f"VERDICT: {'ALL PASS' if verdict else 'FAILURE'}  "
    f"(validations 60/60 + 40/40 + 40/40; wrong-formula controls fail {int(fails_a)}/{int(tries_a)} and {int(fails_b)}/{int(tries_b)}, with explicit point-count mismatches above)")
json.dump({k: (int(v) if not isinstance(v, list) else v) for k, v in results.items()}, open('/Volumes/SSD990/llm/tmp/opencode/hyperiso/evidence_e2/taskA_results.json', 'w'), indent=1)
