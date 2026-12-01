exec(open("block_invariance.py").read().split("# (c) global")[0])
# many more relation instances
rngI = np.random.default_rng(77)
inst2 = []
for _ in range(600):
    m = tuple(int(x) for x in rngI.integers(0,4,4)); i = tuple(int(x) for x in rngI.integers(0,4,4))
    j = tuple(int(x) for x in rngI.integers(0,4,4)); k = tuple(int(x) for x in rngI.integers(0,4,4))
    l = tuple((2*m[dd]-i[dd]-j[dd]-k[dd])%4 for dd in range(4))
    chi = tuple(int(x) for x in rngI.integers(0,2,4))
    inst2.append((i,j,k,l, tuple((m[dd]-i[dd])%4 for dd in range(4)), tuple((m[dd]-j[dd])%4 for dd in range(4)),
                  tuple((m[dd]-k[dd])%4 for dd in range(4)), tuple((m[dd]-l[dd])%4 for dd in range(4)), chi))
def dev_many(Q, insts):
    worst = 0
    for i,j,k,l,ip,jp,kp,lp,chi in insts:
        lhs = S(Q,i,j,chi)*S(Q,k,l,chi); rhs = S(Q,ip,jp,chi)*S(Q,kp,lp,chi)
        if abs(lhs) > 1e-6: worst = max(worst, abs(lhs-rhs)/abs(lhs))
    return worst
print("truth, 660 instances: %.2e" % dev_many(Q0, inst + inst2))
for al0 in (0, 5, 9, 15):
    Vb = {a2: V[a2].copy() for a2 in V}; Vb[al0] = Vb[al0]*(-1)
    print("row flip alpha=%2d : deviation over 660 instances = %.2e" % (al0, dev_many(Qof(Vb), inst + inst2)))
# also a beta-block flip with many instances (control)
Vb = {a2: V[a2].copy() for a2 in V}
for k4 in range(256):
    d = digs(k4)
    if sum((d[k]%2)<<k for k in range(4)) == 3:
        for al in range(16): Vb[al][tuple(d)] *= -1
print("beta=3 block flip (control): %.2e" % dev_many(Qof(Vb), inst + inst2))
# does a row flip change Igusa's J?  (J depends on individual even constants)
