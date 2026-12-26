import sys
P = int(sys.argv[1])
head = open("walk_rand3_rev.sage").read().split("insts = R.random_instances(int(13), int(24))")[0]
TMP = "tr_defs_%d.sage" % P; open(TMP, "w").write(head.replace("P = 19", "P = %d" % P)); load(TMP)
by_word = {" ".join(w): key for key, (w, Pw_, Ew_) in WORDS.items()}
insts = R.random_instances(int(13), int(8))
w = "Dshear01 T_22 S T_03 T_22"; key = by_word[w]; word, Pw, Ew = WORDS[key]
st, res = step(V16, word, Pw, Ew, insts, tw); Vp = res[0]
K = tw.K
def phase(t, c):   # theta-characteristic translation: theta[c](z) = phase * theta[c+t](0) at z = t/2? use the standard: theta[c](t) = phase * theta[c + t](0) with phase depending on c and t
    al0, be0 = t; al, be = c
    return (-1) ** (T.dot_parity(al0, be) + T.dot_parity(al, be0) + T.dot_parity(al0, be0))
found = []
for al0 in range(16):
    for be0 in range(16):
        lam = None; ok = True
        for al in range(16):
            for be in range(16):
                if T.parity(al, be) != 0: continue
                src = V16[(al ^^ al0)][(be ^^ be0)]
                ph = (-1) ** (T.dot_parity(al0, be) + T.dot_parity(al, be0) + T.dot_parity(al0, be0))
                tgt = Vp[al][be]
                if src == 0:
                    if tgt != 0: ok = False; break
                else:
                    r = tgt / (ph * src)
                    if lam is None: lam = r
                    elif r != lam: ok = False; break
            if not ok: break
        if ok: found.append(((al0, be0), lam))
print("q=%d translations t with V'[c] = lam*phase*V16[c+t]: %s" % (P, found[:3]))
