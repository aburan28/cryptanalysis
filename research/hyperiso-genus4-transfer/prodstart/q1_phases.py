"""q1_phases.py -- QUESTION 1: recover the mu_4 phase vector from the quartic relations,
with the KNOWN dictionary and the KNOWN fourth powers (curve 1 over F_19).

State parametrisation:  V16[al][be] = t[al][be] * i^{k[al][be]},  k in Z/4,  t = fixed 4th root
of the known theta^4 (we use F.fourth_root, deterministic).  Q = D2(V16) is linear in V16,
hence Q = sum_c i^{k_c} Q_c with Q_c = D2(t_c e_c) precomputed -> fast evaluation.
"""
import sys, os, json, pickle, time, random
import numpy as np

sys.path.insert(0, "/Volumes/SSD990/llm/tmp/opencode/hyperiso/prodstart")
sys.path.insert(0, "/Volumes/SSD990/llm/tmp/opencode/hyperiso/impl_fq/core")
import field, theta_maps as T, riemann as R
import fastrel

P = int(sys.argv[1]) if len(sys.argv) > 1 else 19
F = field.Fq2Field(P)
HERE = "/Volumes/SSD990/llm/tmp/opencode/hyperiso/prodstart"
tr = pickle.load(open(os.path.join(HERE, "truths_p%d.pkl" % P), "rb"))
V16, Qtrue = tr["V16"], tr["Q"]
data = json.load(open(os.path.join(HERE, "data_p%d.json" % P)))
chars = [tuple(c) for (c, s, z) in data["pairs"]]
C = len(chars)
t4 = {c: V16[c[0]][c[1]] ** 4 for c in chars}
tcan = {c: F.fourth_root(t4[c]) for c in chars}       # canonical 4th roots
ptrue = {}
for c in chars:
    w = V16[c[0]][c[1]] / tcan[c]
    ptrue[c] = [j for j in range(4) if F.i ** j == w][0]

# ---- Q_c = D2( t_c * e_c ) as int arrays (N,256,2)
Qc = np.zeros((C, 256, 2), dtype=np.int64)
for idx, c in enumerate(chars):
    E = [[F.zero for _ in range(16)] for _ in range(16)]
    E[c[0]][c[1]] = tcan[c]
    q = T.Q_from_V16(E)
    Qc[idx, :, 0] = [v.x for v in q]
    Qc[idx, :, 1] = [v.y for v in q]


def build_Q(k):
    """k: (N,C) int array in Z/4 -> Q (N,256,2) int64 mod p."""
    k = np.atleast_2d(k)
    xr = np.array([1, 0, -1, 0], dtype=np.int64)[k]
    xi = np.array([0, 1, 0, -1], dtype=np.int64)[k]
    xr = xr.astype(np.int64); xi = xi.astype(np.int64)
    qr = (xr @ Qc[:, :, 0] - xi @ Qc[:, :, 1]) % P
    qi = (xr @ Qc[:, :, 1] + xi @ Qc[:, :, 0]) % P
    return np.stack([qr, qi], axis=-1)


# ---- instance pools
pool_small = R.fixed_instances() + R.random_instances(11, 60)
pool_big = R.default_instances() + R.random_instances(12, 250)
ev_small = fastrel.RelEval(P, pool_small)
ev_big = fastrel.RelEval(P, pool_big)

# sanity: fast evaluator agrees with the reference checker
def check_state(k_vec):
    V = [[V16[al][be] * (F.i ** int(k_vec[chars.index((al, be))])) if (al, be) in chars else F.zero
          for be in range(16)] for al in range(16)]
    return V

def reference_viol(Qarr, instances):
    q = [F.elt(int(x), int(y)) for (x, y) in Qarr]
    return R.checker(q, instances)["n_violations"]

ktrue = np.array([ptrue[c] for c in chars], dtype=np.int64)
Qt = build_Q(ktrue)
v_fast = int(ev_small.violations(Qt)[0])
v_ref = reference_viol(Qt[0], pool_small)
print("sanity: fast=%d reference=%d  (truth must be 0/0)" % (v_fast, v_ref))
assert v_fast == v_ref == 0

t0 = time.time()
for _ in range(20):
    ev_big.violations(Qt)
print("evaluation speed: %.2f ms per state on a %d-instance pool"
      % ((time.time() - t0) / 20 * 1000, len(pool_big)))

# ---------------------------------------------------------------- (1) solution set
print("\n== (1) solution set with the known dictionary ==")
cnt = bad = 0
variants = []
for b1 in range(16):
    for b2 in range(16):
        for z in range(4):
            kk = (ktrue + np.array([(2 * ((T.dot_parity(c[0], b1) + T.dot_parity(c[1], b2)) % 2) + z) % 4
                                    for c in chars])) % 4
            variants.append(kk)
V = ev_big.violations(build_Q(np.array(variants)))
print("coset {zeta * (-1)^{<al,b1>+<be,b2>}}: %d variants, %d with violations"
      % (len(variants), int((V > 0).sum())))
print("=> the solution set contains (at least) 1024 states = Z/4 x (Z/2)^8.")

rng = random.Random(7)
rnd = np.array([[rng.randrange(4) for _ in range(C)] for _ in range(2000)])
Vr = ev_big.violations(build_Q(rnd))
print("random phase vectors: %d/2000 violate; mean violations %.1f of %d"
      % (int((Vr > 0).sum()), Vr.mean(), len(pool_big)))
print("search-space accounting: |Z/4|^126 = 4^126 = 2^252 = %.1e ; solution set >= 2^10"
      % (4.0 ** 126))
print("  -> random-search success probability <= 2^10 / 2^252 = 2^-242 = %.1e" % (2.0 ** -242))

# ---------------------------------------------------------------- (2) local structure
print("\n== (2) energy landscape around the truth (flip k phases) ==")
for kflip in (1, 2, 4, 8, 16, 32, 64, 126):
    vs = []
    for _ in range(5 if kflip < 64 else 3):
        kk = ktrue.copy()
        pos = rng.sample(range(C), kflip)
        for p in pos:
            kk[p] = (kk[p] + rng.randrange(1, 4)) % 4
        vs.append(int(ev_big.violations(build_Q(kk))[0]))
    print("  flips=%3d: violations %s (of %d)" % (kflip, vs, len(pool_big)))

# ---------------------------------------------------------------- (3) local search
print("\n== (3) local search / optimisation ==")


def energy(kvec, ev):
    return int(ev.violations(build_Q(kvec))[0])


best_overall = 10 ** 9
best_k = None
t0 = time.time()
for trial in range(6):
    k = np.array([rng.randrange(4) for _ in range(C)], dtype=np.int64)
    e = energy(k, ev_small)
    for sweep in range(12):
        improved = False
        order = list(range(C))
        rng.shuffle(order)
        for c in order:
            cur = k[c]
            bestv, beste = cur, e
            for v in range(4):
                if v == cur:
                    continue
                k[c] = v
                ee = energy(k, ev_small)
                if ee < beste:
                    beste, bestv = ee, v
            k[c] = bestv
            if beste < e:
                e = beste
                improved = True
        if not improved:
            break
    ee_big = energy(k, ev_big)
    if ee_big < best_overall:
        best_overall, best_k = ee_big, k.copy()
    print("  coordinate-descent restart %d: best energy (small pool) %d, on big pool %d (%.1fs)"
          % (trial, e, ee_big, time.time() - t0))
print("  best after coordinate descent: %d violations of %d" % (best_overall, len(pool_big)))

# simulated annealing (violation count objective)
best_ann = 10 ** 9
t0 = time.time()
for trial in range(3):
    k = np.array([rng.randrange(4) for _ in range(C)], dtype=np.int64)
    e = energy(k, ev_small)
    T0, Tend, steps = 4.0, 0.02, 4000
    for step in range(steps):
        temp = T0 * (Tend / T0) ** (step / steps)
        c = rng.randrange(C)
        old = k[c]
        new = rng.randrange(4)
        if new == old:
            continue
        k[c] = new
        e2 = energy(k, ev_small)
        if e2 <= e or rng.random() < np.exp(-(e2 - e) / temp):
            e = e2
        else:
            k[c] = old
    eb = energy(k, ev_big)
    best_ann = min(best_ann, eb)
    print("  annealing restart %d: big-pool energy %d (%.1fs)" % (trial, eb, time.time() - t0))
print("  best after annealing: %d violations of %d" % (best_ann, len(pool_big)))
print("\n(truth has 0; any nonzero value is a rejection)")
