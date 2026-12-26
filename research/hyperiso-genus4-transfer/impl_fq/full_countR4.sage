# Census at the START for CURVE 2 (branch points [-31,-22,-17,-6,3,8,15,26,33]) at prime p.
import sys, collections, time
P = int(sys.argv[1]); OUT = "censusR4_%d.txt" % P
head = open("walk_rand3_rev.sage").read().split("insts = R.random_instances(int(13), int(24))")[0]
head = head.replace("../impl_m3/transport_pairs.json", "../impl_m3/transport_pairs_d.json").replace("../impl_m3/g4_data.json", "../impl_m3/g4d_data.json")
JSON_A = [-40, -25, -19, -8, 4, 11, 18, 27, 36]
TMPF = 'walk_rand3_revdefs_c4_%d.sage' % P
open(TMPF,"w").write(head.replace("P = 19", "P = %d" % P))
load(TMPF)
import os as _os; assert a_br == JSON_A, ("WRONG DATA LOADED", a_br); assert P == int(sys.argv[1]), ("WRONG PRIME LOADED", P)
insts = R.random_instances(int(13), int(8))
hist = collections.Counter(); t0 = time.time(); out = open(OUT, "a")
START = int(sys.argv[2]) if len(sys.argv) > 2 else 0
KEYS = list(WORDS.keys())
for n_, key in enumerate(KEYS[START:]):
    n_ = n_ + START
    word, Pw, Ew = WORDS[key]; status, res = step(V16, word, Pw, Ew, insts, tw)
    if status != "OK": hist[status] += 1; out.write("%s\t%s\n" % (status, " ".join(word))); continue
    Vp16 = res[0]; J0 = SCH.J_of(Vp16)[0] == 0; nz = sum(1 for al in range(16) for be in range(16) if Vp16[al][be] != 0)
    van = sorted((al,be) for al in range(16) for be in range(16) if T.parity(al,be)==0 and Vp16[al][be]==0)
    hist[(bool(J0), nz)] += 1
    if J0: out.write("J0\tnz=%d\t%s\t%s\n" % (nz, " ".join(word), van))
    if n_ % 100 == 99:
        out.write("PROGRESS %d %.0fs %s\n" % (n_+1, time.time()-t0, dict(hist))); out.flush()
out.write("DONE %d in %.0fs: %s\n" % (START + sum(hist.values()), time.time()-t0, dict(hist))); out.close()
