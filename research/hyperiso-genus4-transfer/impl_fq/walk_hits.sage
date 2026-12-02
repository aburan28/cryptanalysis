# Corrected hitting experiment: from a non-Jacobian state A, sample random kernels; classify each quotient by
# nz, per-coset vanishing, and the NON-TRIVIAL Schottky condition (pi_i not all zero and J == 0).
import sys, collections, time
P = int(sys.argv[1]); N = int(sys.argv[2]); WHICH = sys.argv[3] if len(sys.argv) > 3 else "step1"
head = open("walk_rand3.sage").read().split("insts = R.random_instances(int(13), int(24))")[0]
TMP = "wh_defs_%d.sage" % P; open(TMP, "w").write(head.replace("P = 19", "P = %d" % P)); load(TMP)
by_word = {" ".join(w): key for key, (w, Pw_, Ew_) in WORDS.items()}
insts = R.random_instances(int(13), int(8))
# build the starting state: step-1 state of the walk (seed 7) or the start
A = V16
if WHICH == "step1":
    rng = pyrandom.Random(int(7)); keys = list(WORDS.keys()); rng.shuffle(keys)
    w1, Pw1, Ew1 = WORDS[keys[0]]; st, r1 = step(V16, w1, Pw1, Ew1, insts, tw); assert st == "OK", st
    A = r1[0]
    print("start state: step-1 codomain (non-Jacobian)")
elif WHICH == "step3":
    rng = pyrandom.Random(int(7)); keys = list(WORDS.keys()); rng.shuffle(keys)
    V = V16
    for s in range(3):
        w, Pw, Ew = WORDS[keys[s]]; st, r = step(V, w, Pw, Ew, insts, tw)
        if st == "EXTEND":
            tw = Tower(2*tw.deg, tw); st, r = step(V, w, Pw, Ew, insts, tw)
        assert st == "OK", (st, s); V = r[0]
    A = V
    print("start state: step-3 codomain (non-Jacobian, nz should be 134 at q=19)")
else:
    print("start state: the transported start")
def classify(V):
    zeros = set((al, be) for al in range(16) for be in range(16) if T.parity(al, be) == 0 and V[al][be] == 0)
    per = [sum(1 for c in cs if c in zeros) for cs in SCH.COSETS]
    pis = []
    for cs in SCH.COSETS:
        p = V[cs[0][0]][cs[0][1]]
        for (al, be) in cs[1:]: p = p * V[al][be]
        pis.append(p)
    J, p1, p2, p3 = SCH.J_of(V)
    trivial = all(len([c for c in cs if c in zeros]) > 0 for cs in SCH.COSETS)
    return len(zeros), per, trivial, (J == 0), (p1 == 0 or p2 == 0 or p3 == 0)
rng = pyrandom.Random(int(2026)); allw = list(WORDS.values()); rng.shuffle(allw)
hist = collections.Counter(); t0 = time.time(); hits = []
for i, (w, Pw, Ew) in enumerate(allw[:N]):
    st, res = step(A, w, Pw, Ew, insts, tw)
    if st == "EXTEND":
        tw = Tower(2*tw.deg, tw)
        st, res = step(A, w, Pw, Ew, insts, tw)
    if st != "OK": hist[st] += 1; continue
    V = res[0]; nz, per, trivial, J0, somezero = classify(V)
    key = ("trivial" if trivial else ("J0" if J0 else "nonJ"))
    hist[(key, nz)] += 1
    if J0 and not trivial:
        hits.append((" ".join(w), nz, per)); print("NON-TRIVIAL J0: '%s' nz=%d per-coset=%s" % (" ".join(w), nz, per), flush=True)
    if i % 25 == 24:
        print("PROGRESS %d %.0fs %s" % (i+1, time.time()-t0, dict(hist)), flush=True)
print("DONE %d in %.0fs: %s" % (N, time.time()-t0, dict(hist)))
print("non-trivial J0 hits:", hits)
