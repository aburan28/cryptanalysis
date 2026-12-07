P = 19
head = open("walk_rand3_rev.sage").read().split("insts = R.random_instances(int(13), int(24))")[0]
TMP = "wc_defs.sage"; open(TMP, "w").write(head.replace("P = 19", "P = %d" % P)); load(TMP)
by_word = {" ".join(w): key for key, (w, Pw_, Ew_) in WORDS.items()}
insts = R.random_instances(int(13), int(8))
K = tw.K
def ratios(V):
    ents = [(al, be) for al in range(16) for be in range(16) if T.parity(al, be) == 0 and V[al][be] != 0]
    v0 = V[ents[0][0]][ents[0][1]] ** 4
    return [(V[a][b] ** 4 / v0) for (a, b) in ents]
def fielddeg(x):
    for d in (1, 2, 4):
        if x ** (P ** d) == x: return d
    return None
rs = ratios(V16)
degs = [fielddeg(x) for x in rs]
print("START: ratio field degrees:", {d: degs.count(d) for d in set(degs)})
for w in ("Dshear01 T_22 S T_03 T_22",):
    word, Pw, Ew = WORDS[by_word[w]]; st, res = step(V16, word, Pw, Ew, insts, tw); assert st == "OK"
    rs2 = ratios(res[0]); degs2 = [fielddeg(x) for x in rs2]
    print("QUOTIENT (%s): ratio field degrees:" % w, {d: degs2.count(d) for d in set(degs2)})
    nonrat = [x for x in rs2 if fielddeg(x) != 1]
    print("   first non-rational ratio:", nonrat[0] if nonrat else None, " min poly:", nonrat[0].minpoly() if nonrat else None)
    # are the ratios' multiset invariant under Frobenius? (should be: multiset of a rational multiset)
    frob = sorted(str(x ** P) for x in rs2); orig = sorted(str(x) for x in rs2)
    print("   multiset invariant under Frobenius (x -> x^19):", frob == orig)
