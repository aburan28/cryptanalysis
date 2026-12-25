# From the step-1 ppav A (walk seed 7, key[0]), quotient by the four hyperelliptic-producing kernels;
# identify the DUAL (back-step to Jac(H)) by comparing with the start V16 up to a global scalar and signs.
import sys
P = int(sys.argv[1])
head = open("walk_rand3.sage").read().split("insts = R.random_instances(int(13), int(24))")[0]
TMP = "backstep_defs_%d.sage" % P; open(TMP, "w").write(head.replace("P = 19", "P = %d" % P)); load(TMP)
by_word = {" ".join(w): key for key, (w, Pw_, Ew_) in WORDS.items()}
insts = R.random_instances(int(13), int(8))
# the walk (seed 7) uses the OLD (forward) word table: its step-1 kernel is keys[0] of lagrangian_words_py.
OLDW = pickle.load(open("lagrangian_words_py.pkl", "rb"))
rng = pyrandom.Random(int(7)); keys = list(OLDW.keys()); rng.shuffle(keys)
w1, Pw1, Ew1 = OLDW[keys[0]]; st1, r1 = step(V16, w1, Pw1, Ew1, insts, tw); assert st1 == "OK", st1
A = r1[0]
print("q=%d  step-1 kernel: %s" % (P, " ".join(w1)))
words = ["T_00 T_33 S", "T_11 T_01 T_02 S Dshear23 Dshear02", "T_11 T_33 T_03 S Dshear12 Dshear01", "T_11 T_12 S Dshear13"]
V0 = {(al, be) for al in range(16) for be in range(16) if V16[al][be] == 0}
for wd in words:
    key = by_word[wd]; w, Pw, Ew = WORDS[key]; st, r = step(A, w, Pw, Ew, insts, tw)
    if st != "OK": print("%-40s %s" % (wd, st)); continue
    Vp = r[0]
    # compare with the start: ratio Vp/V16 on the common nonzero support
    vals = []
    for al in range(16):
        for be in range(16):
            if T.parity(al, be) == 0:
                x, y = Vp[al][be], V16[al][be]
                if y != 0 and x != 0: vals.append(y.inverse() * x)
    if vals:
        c0 = vals[0]; same = all(v == c0 for v in vals); alt = all(v == c0 or v == -c0 for v in vals)
    else: same = alt = False
    V0p = {(al, be) for al in range(16) for be in range(16) if Vp[al][be] == 0}
    print("%-40s nz=%2d ; zero set equals start's: %s ; V' proportional to V16: %s (up to signs: %s)" % (wd, sum(1 for al in range(16) for be in range(16) if Vp[al][be] != 0), V0p == V0, same, alt))
