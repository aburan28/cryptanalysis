import sys
P = int(sys.argv[1])
head = open("walk_rand3_rev.sage").read().split("insts = R.random_instances(int(13), int(24))")[0]
TMP = "triple_defs_%d.sage" % P; open(TMP, "w").write(head.replace("P = 19", "P = %d" % P)); load(TMP)
by_word = {" ".join(w): key for key, (w, Pw_, Ew_) in WORDS.items()}
insts = R.random_instances(int(13), int(8))
w = "Dshear01 T_22 S T_03 T_22"; key = by_word[w]; word, Pw, Ew = WORDS[key]
st, res = step(V16, word, Pw, Ew, insts, tw); assert st == "OK"
Vp = res[0]
z0 = {(al, be) for al in range(16) for be in range(16) if V16[al][be] == 0}
zp = {(al, be) for al in range(16) for be in range(16) if Vp[al][be] == 0}
print("q=%d zero sets: start %d, quotient %d ; equal: %s ; quotient zero set: %s" % (P, len(z0), len(zp), z0 == zp, sorted(zp)))
vals = []
for al in range(16):
    for be in range(16):
        if T.parity(al, be) == 0 and V16[al][be] != 0 and Vp[al][be] != 0: vals.append(Vp[al][be] / V16[al][be])
c0 = vals[0]; same = all(v == c0 for v in vals); pm = all(v == c0 or v == -c0 for v in vals)
print("   V' proportional to V16: %s (up to signs %s) on %d common nonzero entries" % (same, pm, len(vals)))
# is the quotient's zero set a theta-null 'hyperelliptic configuration'? check if it is the START's zero set moved by a level-2 affine map c -> c + t
for al0 in range(16):
    for be0 in range(16):
        pass
print("   survivors:", res[1], " J==0:", SCH.J_of(Vp)[0] == 0)
