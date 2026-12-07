P = 19
head = open("walk_rand3_rev.sage").read().split("insts = R.random_instances(int(13), int(24))")[0]
TMP = "wc3_defs.sage"; open(TMP, "w").write(head.replace("P = 19", "P = %d" % P)); load(TMP)
by_word = {" ".join(w): key for key, (w, Pw_, Ew_) in WORDS.items()}
insts = R.random_instances(int(13), int(8))
word, Pw, Ew = WORDS[by_word["Dshear01 T_22 S T_03 T_22"]]
st, res = step(V16, word, Pw, Ew, insts, tw); Vp = res[0]
ents = [(al, be) for al in range(16) for be in range(16) if T.parity(al, be) == 0 and Vp[al][be] != 0]
v0 = Vp[ents[0][0]][ents[0][1]] ** 8
vals = [Vp[a][b] ** 8 / v0 for (a, b) in ents]
from collections import Counter
S = Counter(vals); T = Counter([x ** P for x in vals])
print("multiset of 8th powers (4th powers squared) Frobenius-stable:", S == T)
def deg(x):
    for d in (1, 2, 4):
        if x ** (P ** d) == x: return d
print("degree counts:", dict(Counter(deg(x) for x in vals)))
# also the START control: V16^8 ratios should be rational
v0s = V16[ents[0][0]][ents[0][1]] ** 8
valsS = [V16[a][b] ** 8 / v0s for (a, b) in ents]
print("START 8th-power ratios all in F_19:", all(x ** P == x for x in valsS))
open("quotient_w2.txt", "w").write(" ".join(str(x) for x in vals))
