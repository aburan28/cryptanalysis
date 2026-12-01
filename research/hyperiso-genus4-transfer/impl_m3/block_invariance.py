# Which rephasings of the TRUE level-(2,2) constants preserve the Riemann relations?
#  (a) scale a whole beta-block (all V[al, b] with b = beta mod 2, lifts included) by zeta in mu_4
#  (b) scale a whole alpha-row (all beta) by zeta
#  (c) scale ALL constants by zeta (projective - must be invariant)
exec(open("flip_test3.py").read().split("rng = np.random.default_rng(3)")[0])   # V, Qof, dev, Q0, base, enc, digs
print("true deviation: %.2e" % dev(Q0))
def digs4(k4): return [(k4//(4**k))%4 for k in range(4)]
# (c) global
Vg = {a2: V[a2]*(-1) for a2 in V}; print("global -1: %.2e" % dev(Qof(Vg)))
Vg = {a2: V[a2]*1j for a2 in V};  print("global i : %.2e" % dev(Qof(Vg)))
# (a) block scalings
res_a = []
for beta in range(16):
    Vb = {a2: V[a2].copy() for a2 in V}
    for k4 in range(256):
        d = digs4(k4)
        if sum((d[k]%2)<<k for k in range(4)) == beta:
            for al in range(16): Vb[al][tuple(d)] *= -1
    res_a.append((beta, dev(Qof(Vb))))
print("(a) beta-block sign flips that PRESERVE relations:", [b for b, dv in res_a if dv < 1e-8])
print("    beta-blocks that BREAK:", [b for b, dv in res_a if dv >= 1e-8])
# (a') block scaling by i
res_ai = []
for beta in range(16):
    Vb = {a2: V[a2].copy() for a2 in V}
    for k4 in range(256):
        d = digs4(k4)
        if sum((d[k]%2)<<k for k in range(4)) == beta:
            for al in range(16): Vb[al][tuple(d)] *= 1j
    res_ai.append((beta, dev(Qof(Vb))))
print("(a') beta-block i-scalings that PRESERVE:", [b for b, dv in res_ai if dv < 1e-8])
# (b) alpha-row scalings by -1
res_b = []
for al0 in range(16):
    Vb = {a2: V[a2].copy() for a2 in V}
    Vb[al0] = Vb[al0]*(-1)
    res_b.append((al0, dev(Qof(Vb))))
print("(b) alpha-row sign flips that PRESERVE:", [a for a, dv in res_b if dv < 1e-8])
