# Certify quotient states with 200 FRESH relation instances: for words that are J==0 at one prime and J!=0 at another.
import sys
P = int(sys.argv[1]); words = [w for w in open(sys.argv[2]).read().split("\n") if w]
head = open("walk_rand3_rev.sage").read().split("insts = R.random_instances(int(13), int(24))")[0]
TMP = "certify_defs_%d.sage" % P; open(TMP, "w").write(head.replace("P = 19", "P = %d" % P)); load(TMP)
by_word = {" ".join(w): key for key, (w, Pw_, Ew_) in WORDS.items()}
insts = R.random_instances(int(13), int(8))
for word in words:
    key = by_word[word]; w, Pw, Ew = WORDS[key]; status, res = step(V16, w, Pw, Ew, insts, tw)
    if status != "OK": print("q=%d %-30s %s" % (P, word, status)); continue
    Vp16 = res[0]; summ = R.checker(T.Q_from_V16(Vp16), R.random_instances(int(2026), int(200)))
    J = SCH.J_of(Vp16)[0]; nz = sum(1 for al in range(16) for be in range(16) if Vp16[al][be] != 0)
    print("q=%d %-30s codomain: violations %d / %d non-degenerate fresh instances ; J == 0 ? %s ; nonzero %d ; survivors %d" % (P, word, summ["n_violations"], summ["n_instances"] - summ["n_degenerate"], J == 0, nz, res[1]))
