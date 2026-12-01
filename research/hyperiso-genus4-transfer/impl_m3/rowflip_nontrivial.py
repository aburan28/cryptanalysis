# RE-TEST with the CORRECT character sign (-1)^{sum (t_k/2) chi_k}  (t in {0,2}^4).
# Are row flips still a symmetry of the quartic relations?  And beta-block flips?
exec(open("flip_test2.py").read().split("cands = []")[0])   # V, Qof, Q0 (trivial-chi S) ...
def S2(Q, i, j, chi):           # correct character
    tot = 0j
    for t in T2:
        sgn = (-1)**sum((t[k]//2)*chi[k] for k in range(4))
        ii = tuple((i[k]+t[k])%4 for k in range(4)); jj = tuple((j[k]+t[k])%4 for k in range(4))
        tot += sgn*Q[ii]*Q[jj]
    return tot
rngI = np.random.default_rng(11)
inst = []
for _ in range(400):
    m = tuple(int(x) for x in rngI.integers(0,4,4)); i = tuple(int(x) for x in rngI.integers(0,4,4))
    j = tuple(int(x) for x in rngI.integers(0,4,4)); k = tuple(int(x) for x in rngI.integers(0,4,4))
    l = tuple((2*m[dd]-i[dd]-j[dd]-k[dd])%4 for dd in range(4))
    chi = tuple(int(x) for x in rngI.integers(0,2,4))
    inst.append((i,j,k,l, tuple((m[dd]-i[dd])%4 for dd in range(4)), tuple((m[dd]-j[dd])%4 for dd in range(4)),
                 tuple((m[dd]-k[dd])%4 for dd in range(4)), tuple((m[dd]-l[dd])%4 for dd in range(4)), chi))
def dev2(Q, ref=None):
    """deviation over instances NON-degenerate on the reference state (default: Q itself)."""
    worst = 0.0; nused = 0
    for i,j,k,l,ip,jp,kp,lp,chi in inst:
        if not any(chi): continue                      # nontrivial characters only
        if ref is not None:
            l0 = S2(ref,i,j,chi)*S2(ref,k,l,chi); r0 = S2(ref,ip,jp,chi)*S2(ref,kp,lp,chi)
            if abs(l0) < 1e-6 or abs(r0) < 1e-6: continue
        lhs = S2(Q,i,j,chi)*S2(Q,k,l,chi); rhs = S2(Q,ip,jp,chi)*S2(Q,kp,lp,chi)
        nused += 1
        worst = max(worst, abs(lhs-rhs)/max(abs(lhs),abs(rhs)))
    return worst, nused
w0, n0 = dev2(Q0)
print("TRUE state, non-degenerate nontrivial-chi instances: %d used, max deviation %.2e" % (n0, w0))
for al0 in (0, 5, 12):
    Vb = {a2: V[a2].copy() for a2 in V}; Vb[al0] = Vb[al0]*(-1)
    w, n = dev2(Qof(Vb), ref=Q0)
    print("ROW flip al=%2d : deviation %.2e over the same %d instances -> %s" % (al0, w, n, "DETECTED" if w > 1e-6 else "blind"))
for rows_ in [(0,1), (3,9,15)]:
    Vb = {a2: V[a2].copy() for a2 in V}
    for al0 in rows_: Vb[al0] = Vb[al0]*(-1)
    w, n = dev2(Qof(Vb), ref=Q0); print("ROWS flip %s : deviation %.2e" % (str(rows_), w))
Vb = {a2: -V[a2] for a2 in V}
w, n = dev2(Qof(Vb), ref=Q0); print("ALL rows flipped (projective): deviation %.2e" % w)
Vb = {a2: V[a2].copy() for a2 in V}
for k4 in range(256):
    d = [(k4//(4**k))%4 for k in range(4)]
    if sum((d[k]%2)*2**k for k in range(4)) == 3:
        for al in range(16): Vb[al][tuple(d)] *= -1
w, n = dev2(Qof(Vb), ref=Q0); print("beta=3 block flip: deviation %.2e" % w)
# a single base-constant mu_4 flip (lift-consistent), to be sure:
al, b4 = 0, (0,0,1,0)
Vb = {a2: V[a2].copy() for a2 in V}
for kk in range(16):
    lift = tuple((b4[dd] + 2*((kk>>dd)&1)) % 4 for dd in range(4)); Vb[al][lift] *= 1j
w, n = dev2(Qof(Vb), ref=Q0); print("single base i-flip (al=0,b4=(0,0,1,0)): deviation %.2e" % w)
