# Reproduce the walk's first two steps at q=19 and dump, for each, the anchor sign vector eps and the state.
import sys, pickle, numpy as np
P = 19
head = open("walk_rand3.sage").read().split("insts = R.random_instances(int(13), int(24))")[0]
TMP = "we_defs.sage"; open(TMP, "w").write(head); load(TMP)
by_word = {" ".join(w): key for key, (w, Pw_, Ew_) in WORDS.items()}
insts = R.random_instances(int(13), int(8))
def step_eps(V16, word, Pw, Ew, insts, tw):
    V16 = tw.embed(V16); V = lift(V16); Vg = structure_change(V, Pw, Ew, tw)
    a = [Vg[al][0] for al in range(16)]
    D = [sum(a[e]*a[al ^^ e] for e in range(16)) for al in range(16)]
    if any(x == 0 for x in D): return "ZERO", None
    if not all(x.is_square() for x in D): return "EXT", None
    rts = [(D[al]/D[0]).sqrt() for al in range(16)]
    k4b = [T.k4_of(bp, 0) for bp in range(16)]
    M = [[sum(Vg[al ^^ e][k4b[bp]]*Vg[e][k4b[bp]] for e in range(16)) for bp in range(16)] for al in range(16)]
    binv = [r.inverse() for r in rts]
    W = [[tw.K(0)]*16 for _ in range(256)]
    for k4 in range(256):
        bpr, kdiv = T.bpr_of(k4), T.kdiv_of(k4)
        for al in range(16):
            if T.parity(al, bpr) == 0 and D[al] != 0:
                v = M[al][bpr]*binv[al]; W[k4][al] = v if not T.dot_parity(al, kdiv) else -v
    sols = solve_anchors(W, insts, tw)
    if len(sols) == 0: return "NOSOL", None
    eps = E15[sols[0]]
    Vp16 = [[tw.K(0)]*16 for _ in range(16)]
    for al in range(16):
        bal = rts[al] if al == 0 or eps[al-1] == 1 else -rts[al]
        for bp in range(16):
            if T.parity(al, bp) == 0 and D[al] != 0: Vp16[al][bp] = M[al][bp]/bal
    return "OK", (Vp16, [int(e) for e in eps], int(len(sols)))
rng = pyrandom.Random(int(7)); keys = list(WORDS.keys()); rng.shuffle(keys)
V = V16; out = []
for s in range(5):
    word, Pw, Ew = WORDS[keys[s]]; st, res = step_eps(V, word, Pw, Ew, insts, tw)
    print("step %d: %s word='%s'" % (s+1, st, " ".join(word)))
    if st != "OK": break
    V = res[0]; out.append((res[1], " ".join(word))); print("   eps:", res[1][:8], "... nsol", res[2])
pickle.dump(out, open("walk_eps.pkl", "wb"))
