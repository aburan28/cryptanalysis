# The genuine hyperelliptic quotient (curve 1, triple-hit Richelot kernel) at q=19: extract the multiset of
# theta-constant 4th powers (the Thomae products W_S), normalized projectively, as integers mod 19.
import sys
P = 19
head = open("walk_rand3_rev.sage").read().split("insts = R.random_instances(int(13), int(24))")[0]
TMP = "qw_defs.sage"; open(TMP, "w").write(head.replace("P = 19", "P = %d" % P)); load(TMP)
by_word = {" ".join(w): key for key, (w, Pw_, Ew_) in WORDS.items()}
insts = R.random_instances(int(13), int(8))
w = "Dshear01 T_22 S T_03 T_22"; word, Pw, Ew = WORDS[by_word[w]]
st, res = step(V16, word, Pw, Ew, insts, tw); assert st == "OK"
Vp = res[0]
# the 126 nonzero even characteristics; 4th powers; check they lie in the prime field; normalize by the first
entries = []
for al in range(16):
    for be in range(16):
        if T.parity(al, be) == 0 and Vp[al][be] != 0:
            entries.append((al, be, Vp[al][be] ** 4))
print("n entries:", len(entries))
v0 = entries[0][2]
ratios = [e[2] / v0 for e in entries]
inFp = all(v ** P == v for v in ratios)
print("4th-power RATIOS in F_19:", inFp)
def to_int(x):
    v = x.polynomial().list(); assert len(v) <= 1, x
    return int(v[0]) if v else 0
ints = [to_int(v) for v in ratios]
print("first 12:", ints[:12])
# distinguishability: the multiset should be a multiset of 126 elements of F_19 (many repeats - only 19 possible values!)
import collections
print("multiplicities:", dict(sorted(collections.Counter(ints).items())))
open("quotient_wmult.txt","w").write(" ".join(str(x) for x in ints))
