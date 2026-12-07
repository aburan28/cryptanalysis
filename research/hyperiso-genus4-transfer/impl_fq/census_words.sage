# Sample census at the START for a given curve at prime p over an explicit word list.
import sys, collections, time
P = int(sys.argv[1]); SUF = sys.argv[2]; OUT = "census_%s_%d.txt" % (SUF, P)
head = open("walk_rand3.sage").read().split("insts = R.random_instances(int(13), int(24))")[0]
if SUF: head = head.replace("../impl_m3/transport_pairs.json", "../impl_m3/transport_pairs_%s.json" % SUF).replace("../impl_m3/g4_data.json", "../impl_m3/g4%s_data.json" % SUF)
open("walk_rand3_defs_%s.sage" % (SUF or "x"), "w").write(head.replace("P = 19", "P = %d" % P))
load("walk_rand3_defs_%s.sage" % (SUF or "x"))
by_word = {" ".join(w): key for key, (w, Pw_, Ew_) in WORDS.items()}
insts = R.random_instances(int(13), int(8))
hist = collections.Counter(); t0 = time.time(); out = open(OUT, "w")
for n_, w in enumerate(open("words_%s.txt" % (SUF or "x")).read().split("\n")):
    if not w: continue
    key = by_word[w]; word, Pw, Ew = WORDS[key]; status, res = step(V16, word, Pw, Ew, insts, tw)
    if status != "OK": hist[status] += 1; out.write("%s\t%s\n" % (status, w)); out.flush(); continue
    Vp16 = res[0]; J0 = SCH.J_of(Vp16)[0] == 0; nz = sum(1 for al in range(16) for be in range(16) if Vp16[al][be] != 0)
    hist[(bool(J0), nz)] += 1
    out.write("%s\tnz=%d\t%s\n" % ("J0" if J0 else "nonJ", nz, w)); out.flush()
out.write("DONE %d in %.0fs: %s\n" % (sum(hist.values()), time.time()-t0, dict(hist))); out.close()
