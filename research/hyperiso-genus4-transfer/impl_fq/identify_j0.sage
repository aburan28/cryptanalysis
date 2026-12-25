# At the START (q=19): sample kernels, record (J==0, nz, which constants vanish) for every neighbour;
# for J==0 neighbours print nz and the vanishing even characteristics; classify 126->hyperelliptic pattern.
head = open("walk_rand3.sage").read().split("insts = R.random_instances(int(13), int(24))")[0]
load("density_tmp_19.sage" if False else "walk_rand3_defs19.sage") if False else None
open("walk_rand3_defs19.sage","w").write(head)
load("walk_rand3_defs19.sage")
import collections
insts = R.random_instances(int(13), int(10))
rng2 = pyrandom.Random(int(99)); ks = list(WORDS.keys()); rng2.shuffle(ks)
hist = collections.Counter(); j0 = []
t0 = time.time()
for key in ks[:80]:
    word, Pw, Ew = WORDS[key]; status, res = step(V16, word, Pw, Ew, insts, tw)
    if status != "OK": hist[status] += 1; continue
    Vp16 = res[0]; J0 = SCH.J_of(Vp16)[0] == 0; nz = sum(1 for al in range(16) for be in range(16) if Vp16[al][be] != 0)
    hist[(bool(J0), nz)] += 1
    if J0: j0.append((" ".join(word), nz, sorted((al,be) for al in range(16) for be in range(16) if T.parity(al,be)==0 and Vp16[al][be]==0)))
print("q=19 START, 80 kernels, %.0fs; histogram of (J==0, #nonzero):" % (time.time()-t0))
for k_, v in sorted(hist.items(), key=lambda kv: str(kv[0])): print("   %s : %d" % (k_, v))
print("J==0 neighbours:")
for w, nz, van in j0: print("   word '%s': nz=%d, vanishing even chars: %s" % (w, nz, van))
