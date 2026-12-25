P = 19
head = open("walk_rand3_rev.sage").read().split("insts = R.random_instances(int(13), int(24))")[0]
TMP = "wc2_defs.sage"; open(TMP, "w").write(head.replace("P = 19", "P = %d" % P)); load(TMP)
by_word = {" ".join(w): key for key, (w, Pw_, Ew_) in WORDS.items()}
insts = R.random_instances(int(13), int(8))
word, Pw, Ew = WORDS[by_word["Dshear01 T_22 S T_03 T_22"]]
st, res = step(V16, word, Pw, Ew, insts, tw); Vp = res[0]
ents = [(al, be) for al in range(16) for be in range(16) if T.parity(al, be) == 0 and Vp[al][be] != 0]
v0 = Vp[ents[0][0]][ents[0][1]] ** 4
ratios = [Vp[a][b] ** 4 / v0 for (a, b) in ents]
# Frobenius stability of the MULTISET: for each ratio x, x^19 must be another ratio (with multiplicity)
from collections import Counter
S = Counter(ratios)
T19 = Counter([x ** P for x in ratios])
print("multiset of ratios Frobenius-stable:", S == T19)
if S != T19:
    diff1 = [x for x in S if S[x] > T19.get(x, 0)]; diff2 = [x for x in T19 if T19[x] > S.get(x, 0)]
    print("   lost:", diff1[:3], " gained:", diff2[:3])
# degrees: count by degree over F_19, and whether non-rational elements come in conjugate pairs
def deg(x):
    for d in (1, 2, 4):
        if x ** (P ** d) == x: return d
    return None
cnt = Counter(deg(x) for x in ratios); print("degree counts:", dict(cnt))
nonrat = [x for x in ratios if deg(x) == 2]
pairs = all((x ** P) in Counter(nonrat) for x in nonrat); print("non-rational ratios closed under Frobenius:", pairs)
