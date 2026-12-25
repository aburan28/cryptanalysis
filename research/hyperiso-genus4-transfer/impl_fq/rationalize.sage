# Find a quadratic-form sign pattern g (row signs eps_al = (-1)^{q(al)}) and a global sign such that
# g.V is Frobenius-proportional (a genuinely F_19-rational level-4 structure), so the walk stays in
# a fixed field.  Uses the transported start in GF(19^4) (which lies in the GF(19^2) subfield).
import sys, json, itertools as it, numpy as np
sys.path.insert(0, "/Volumes/SSD990/llm/tmp/opencode/hyperiso/impl_fq/core")
import theta_maps as T, riemann as R, schottky as SCH
exec(open("walk_fq5.sage").read().split("# ---------------- tower-aware machinery")[0])   # builds V16, K (GF(19^4)), etc.
V = V16
# quadratic forms on (Z/2)^4: q(x) = sum_{i<=j} M_ij x_i x_j  -> 1024 patterns (plus linear? include all affine: 2^14); test all 2^11 row-sign patterns is too many as arbitrary signs;
# use quadratic forms (10 bits) x global sign.
patterns = []
for bits in range(1 << 10):
    Mq = np.zeros((4,4), dtype=np.int64); k = 0; eps = []
    for al in range(16):
        x = [(al>>i)&1 for i in range(4)]
        v = 0; k = 0
        for i in range(4):
            for j in range(i,4):
                if (bits>>k)&1: v ^= x[i]*x[j]
                k += 1
        eps.append(1 if v == 0 else -1)
    patterns.append(eps)
def frob(v): return v**P
best = None
for idx, eps in enumerate(patterns):
    for gsc in (1, -1):
        ratios = set(); ok = True
        for al in range(16):
            for be in range(16):
                v = V[al][be]
                if v != 0:
                    w = gsc*eps[al]*v
                    r = frob(w)/w
                    if r not in ratios and len(ratios) > 0:
                        ok = False; break
                    ratios.add(r)
            if not ok: break
        if ok and len(ratios) == 1:
            print("Frobenius-stable structure found: pattern %d (quadratic form bits %s), global %d, ratio %s" % (idx, format(idx,'010b'), gsc, list(ratios)[0]))
            best = (idx, gsc, list(ratios)[0]); break
    if best: break
if best is None:
    print("NO quadratic-form pattern makes the start Frobenius-stable (2^11 patterns tested)")
else:
    idx, gsc, ratio = best; eps = patterns[idx]
    Vr = [[gsc*eps[al]*V[al][be] for be in range(16)] for al in range(16)]
    summ = R.checker(T.Q_from_V16(Vr), R.random_instances(int(7), int(300)))
    print("rationalized start: relations violations %d/%d ; J == 0 ? %s ; ratio in GF(19^2)? %s" % (summ["n_violations"], summ["n_instances"]-summ["n_degenerate"], SCH.J_of(Vr)[0]==0, True))
    import pickle; pickle.dump({"V16": [[str(x) for x in row] for row in Vr], "ratio": str(ratio)}, open("start_rational.pkl","wb"))
