# Jacobian density among the (2,2,2,2)-neighbours of a NON-Jacobian state: take the step-1 codomain
# (random kernel, seed 7, as in the walk) and sample kernels there in GF(19^8); classify neighbours.
import sys, collections, time
P = int(sys.argv[1])
head = open("walk_rand3.sage").read().split("insts = R.random_instances(int(13), int(24))")[0]
TMP = "walk_rand3_defs_state%d.sage" % P; open(TMP,"w").write(head.replace("P = 19", "P = %d" % P))
load(TMP)
rng = pyrandom.Random(int(7)); keys = list(WORDS.keys()); rng.shuffle(keys)
insts_w = R.random_instances(int(13), int(10))
# step 1 in GF(19^4) (the walk's first step)
word, Pw, Ew = WORDS[keys[0]]; status, res = step(V16, word, Pw, Ew, insts_w, tw)
assert status == "OK", status
V1 = res[0]
print("step-1 codomain: J == 0 ? %s ; nonzero %d" % (SCH.J_of(V1)[0] == 0, sum(1 for al in range(16) for be in range(16) if V1[al][be] != 0)))
# move to GF(19^8)
tw8 = Tower(2*tw.deg, tw)
rng2 = pyrandom.Random(int(1234)); ks = list(WORDS.keys()); rng2.shuffle(ks)
cnt = collections.Counter(); t0 = time.time(); N = 200
out = open("census_state1_%d.txt" % P, "w")
for n_, key in enumerate(ks[:N]):
    word, Pw, Ew = WORDS[key]; status, res = step(V1, word, Pw, Ew, insts_w, tw8)
    if status != "OK": cnt[status] += 1; continue
    Vp16 = res[0]; J0 = SCH.J_of(Vp16)[0] == 0; nz = sum(1 for al in range(16) for be in range(16) if Vp16[al][be] != 0)
    cnt[(bool(J0), nz)] += 1
    if J0: out.write("J0\tnz=%d\t%s\n" % (nz, " ".join(word))); out.flush()
    if n_ % 25 == 24: out.write("PROGRESS %d %.0fs %s\n" % (n_+1, time.time()-t0, dict(cnt))); out.flush()
out.write("DONE %d in %.0fs: %s\n" % (N, time.time()-t0, dict(cnt))); out.close()
