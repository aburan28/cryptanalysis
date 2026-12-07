# Class-wise sign solver over C (ground truth known).  For a class beta in (Z/2)^4:
#  instances with m in {0,2}^4 and all of i,j,k,l == beta (mod 2) involve ONLY the 8 rows al _|_ beta.
#  (A) such instances are non-degenerate and hold on the TRUE state;
#  (B) flipping a row al with al.beta even (al _|_ beta) breaks them; flipping al.beta odd does not;
#  (C) START SOLVE: given only the TRUE MAGNITUDES |V| and the vanishing pattern, recover the phases
#      class by class by brute force over mu_4^8 (4^8 per class) against the class instances,
#      then fix inter-class relative phases with mixed instances.  Compare with the truth.
exec(open("flip_test2.py").read().split("cands = []")[0])
def S2(Q, i, j, chi):
    tot = 0j
    for t in T2:
        sgn = (-1)**sum((t[k]//2)*chi[k] for k in range(4))
        ii = tuple((i[k]+t[k])%4 for k in range(4)); jj = tuple((j[k]+t[k])%4 for k in range(4))
        tot += sgn*Q[ii]*Q[jj]
    return tot
def cls(b): return tuple(b[k] % 2 for k in range(4))          # b mod 2 as a tuple
def perp(al, beta): return (bin(al & sum(beta[k]<<k for k in range(4))).count('1') % 2) == 0
rngI = np.random.default_rng(21)
# class instances: m even-lift, all indices in class beta (any lift)
def class_instances(beta_tuple, n=60):
    out = []
    bet = sum(beta_tuple[k]<<k for k in range(4))
    for _ in range(n):
        m = tuple(2*int(x) for x in rngI.integers(0,2,4))
        i = tuple(int(x) for x in rngI.integers(0,4,4)); j = tuple(int(x) for x in rngI.integers(0,4,4))
        k = tuple(int(x) for x in rngI.integers(0,4,4))
        i = tuple((i[dd] & ~1) | beta_tuple[dd] for dd in range(4))   # force class beta
        j = tuple((j[dd] & ~1) | beta_tuple[dd] for dd in range(4))
        k = tuple((k[dd] & ~1) | beta_tuple[dd] for dd in range(4))
        l = tuple((2*m[dd]-i[dd]-j[dd]-k[dd])%4 for dd in range(4))
        chi = tuple(int(x) for x in rngI.integers(0,2,4))
        ip = tuple((m[dd]-i[dd])%4 for dd in range(4)); jp = tuple((m[dd]-j[dd])%4 for dd in range(4))
        kp = tuple((m[dd]-k[dd])%4 for dd in range(4)); lp = tuple((m[dd]-l[dd])%4 for dd in range(4))
        out.append((i,j,k,l,ip,jp,kp,lp,chi))
    return out
def dev_on(Q, insts, ref):
    worst = 0; n = 0
    for i,j,k,l,ip,jp,kp,lp,chi in insts:
        l0 = S2(ref,i,j,chi)*S2(ref,k,l,chi); r0 = S2(ref,ip,jp,chi)*S2(ref,kp,lp,chi)
        if abs(l0) < 1e-6 or abs(r0) < 1e-6: continue
        lhs = S2(Q,i,j,chi)*S2(Q,k,l,chi); rhs = S2(Q,ip,jp,chi)*S2(Q,kp,lp,chi)
        n += 1; worst = max(worst, abs(lhs-rhs)/abs(l0))
    return worst, n
beta = (1,0,0,0)
insts = class_instances(beta, 80)
w, n = dev_on(Q0, insts, Q0)
print("(A) class beta=e0 instances: %d non-degenerate, true-state deviation %.2e" % (n, w))
for al0 in [a for a in range(16) if perp(a, beta)][:2] + [a for a in range(16) if not perp(a, beta)][:2]:
    Vb = {a2: V[a2].copy() for a2 in V}; Vb[al0] = Vb[al0]*(-1)
    w, n = dev_on(Qof(Vb), insts, Q0)
    print("(B) row flip al=%2d (perp to beta: %s): class-instance deviation %.2e -> %s" % (al0, perp(a0 := al0, beta), w, "broken" if w > 1e-6 else "untouched"))
