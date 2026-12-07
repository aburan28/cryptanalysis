import sys, pickle, time, numpy as np
exec(open("walk_random2.py").read().split("# ---------------- BFS over Lagrangians")[0])
WORDS = pickle.load(open("lagrangian_words_py.pkl","rb"))
V16 = project_np(lift_np(enc_arr(V16_0)))
V = lift_np(V16)
ZPOW = np.array([enc(z8(e)) for e in range(8)], dtype=np.int64)
def structure_change(Vflat, Pw, Ew):
    out = Vflat[Pw]; ph = ZPOW[Ew]
    ax, ay = out % P, (out // P) % P; bx, by = ph % P, (ph // P) % P
    return ((ax*bx - ay*by) % P) + P*((ax*by + ay*bx) % P)
def anchor_squares(a):
    D = np.zeros(16, dtype=np.int64)
    for al in range(16):
        s = 0
        for e in range(16): s = fadd(s, mul(a[e], a[al ^ e]))
        D[al] = s
    return D
def check(Vg, tag):
    Vg16 = project_np(Vg.reshape(16,256)); Vf = to_Fq2(Vg16)
    summ = R.checker(T.Q_from_V16(Vf), R.random_instances(int(5), int(150)))
    Ds = anchor_squares(Vg.reshape(16,256)[:, 0]); ratios = [mul(Ds[al], inv(Ds[0])) for al in range(16)]
    nsq = sum(1 for r in ratios if is_square(r))
    J0 = SCH.J_of(Vf)[0] == 0
    print("%-14s relations violations %3d/%3d ; square ratios %2d/16 ; J==0 %s" % (tag, summ["n_violations"], summ["n_instances"]-summ["n_degenerate"], nsq, J0))
check(V, "identity")
for (nm, act, Pg, Eg) in ZOO[:6]:
    Vg = structure_change(V.reshape(-1), Pg, Eg); check(Vg, nm)
# one random word of length 3
key = [k for k,v in WORDS.items() if len(v[0]) == 3][0]; w, Pw, Ew = WORDS[key]
check(structure_change(V.reshape(-1), Pw, Ew), " ".join(w))
