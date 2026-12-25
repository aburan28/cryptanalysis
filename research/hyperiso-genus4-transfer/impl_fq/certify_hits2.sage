# certify quotients at a second prime for words that hit at another prime; data suffix selects the curve.
import sys
SUF = sys.argv[1]; P = int(sys.argv[2]); WL = sys.argv[3]
words = [w for w in open(WL).read().split("\n") if w]
head = open("walk_rand3_rev.sage").read().split("insts = R.random_instances(int(13), int(24))")[0]
if SUF: head = head.replace("../impl_m3/transport_pairs.json", "../impl_m3/transport_pairs_%s.json" % SUF).replace("../impl_m3/g4_data.json", "../impl_m3/g4%s_data.json" % SUF)
TMP = "certify2_defs_%s_%d.sage" % (SUF or "c1", P); open(TMP, "w").write(head.replace("P = 19", "P = %d" % P)); load(TMP)
by_word = {" ".join(w): key for key, (w, Pw_, Ew_) in WORDS.items()}
insts = R.random_instances(int(13), int(8))
for word in words:
    key = by_word[word]; w, Pw, Ew = WORDS[key]; status, res = step(V16, w, Pw, Ew, insts, tw)
    if status != "OK": print("%s q=%d %-32s %s" % (SUF or "c1", P, word, status)); continue
    Vp16 = res[0]; summ = R.checker(T.Q_from_V16(Vp16), R.random_instances(int(3037), int(150)))
    J = SCH.J_of(Vp16)[0]; nz = sum(1 for al in range(16) for be in range(16) if Vp16[al][be] != 0)
    print("%s q=%d %-32s violations %d/%d ; J==0? %s ; nz %d ; survivors %d" % (SUF or "c1", P, word, summ["n_violations"], summ["n_instances"] - summ["n_degenerate"], J == 0, nz, res[1]))
