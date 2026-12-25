# Same decisive test, vectorized: precompute all lifted V[al,b4] once; flips are array edits.
import numpy as np, itertools as it, json
d = json.load(open("g4_data.json"))
tau = np.array([[complex(s.replace(" ","").replace("+-","-")) for s in row] for row in d["omega"]])
def th_all_for_al(al, tau, N=12):
    a = np.array([(al>>i)&1 for i in range(4)], float)/2
    grid = np.array(list(it.product(range(-N,N+1), repeat=4)), dtype=float)
    Q = np.einsum('ni,ij,nj->n', grid, tau, grid)
    w = tau @ a; c0 = a @ (tau @ a)
    q = Q + 2.0*(grid @ w) + c0
    e = np.exp(1j*np.pi*q)
    out = np.zeros((4,4,4,4), dtype=complex)
    for b4 in it.product(range(4), repeat=4):
        out[b4] = np.sum(np.exp(2j*np.pi*(grid @ (np.array(b4,float)/2) + a @ (np.array(b4,float)/2))) * e)
    return out
V = {al: th_all_for_al(al, tau) for al in range(16)}     # V[al][b4] = theta[al/2; b4/2](0|tau)
def Qof(Vd):
    Q = np.zeros((4,4,4,4), dtype=complex)
    for b4 in it.product(range(4), repeat=4):
        Q[b4] = sum(Vd[al][b4] for al in range(16))
    return Q
T2 = [tuple(2*x for x in t0) for t0 in it.product(range(2), repeat=4)]
def S(Q, i, j, chi):
    tot = 0j
    for t in T2:
        sgn = (-1)**sum(t[k]*chi[k] for k in range(4))
        ii = tuple((i[k]+t[k])%4 for k in range(4)); jj = tuple((j[k]+t[k])%4 for k in range(4))
        tot += sgn*Q[ii]*Q[jj]
    return tot
rng = np.random.default_rng(9)
inst = []
for _ in range(60):
    m = tuple(int(x) for x in rng.integers(0,4,4)); i = tuple(int(x) for x in rng.integers(0,4,4))
    j = tuple(int(x) for x in rng.integers(0,4,4)); k = tuple(int(x) for x in rng.integers(0,4,4))
    l = tuple((2*m[dd]-i[dd]-j[dd]-k[dd])%4 for dd in range(4))
    chi = tuple(int(x) for x in rng.integers(0,2,4))
    inst.append((i,j,k,l, tuple((m[dd]-i[dd])%4 for dd in range(4)), tuple((m[dd]-j[dd])%4 for dd in range(4)),
                 tuple((m[dd]-k[dd])%4 for dd in range(4)), tuple((m[dd]-l[dd])%4 for dd in range(4)), chi))
def dev(Q):
    worst = 0
    for i,j,k,l,ip,jp,kp,lp,chi in inst:
        lhs = S(Q,i,j,chi)*S(Q,k,l,chi); rhs = S(Q,ip,jp,chi)*S(Q,kp,lp,chi)
        if abs(lhs) > 1e-6: worst = max(worst, abs(lhs-rhs)/abs(lhs))
    return worst
Q0 = Qof(V)
print("true state: relation deviation = %.2e" % dev(Q0))
cands = []
for al in range(16):
    for b4 in it.product(range(4), repeat=4):
        b2m = sum((b4[k]%2)<<k for k in range(4))
        if bin(al & b2m).count('1')%2 == 0 and abs(V[al][b4]) > 1e-6: cands.append((al,b4))
print("flippable even-nonzero lifted pairs: %d" % len(cands))
for trial, mult in [(0,-1.0), (1,-1.0), (2,1j), (0, 1j)]:
    al, b4 = cands[7*trial if mult == -1.0 else 3]
    V2 = {a2: V[a2].copy() for a2 in V}
    V2[al][b4] *= mult
    print("flip al=%d b4=%s by %s: deviation = %.2e  -> %s" % (al, b4, mult, dev(Qof(V2)),
          "FREE" if dev(Qof(V2)) < 1e-8 else "CONSTRAINED"))
# lift-consistent flip: V[al, b4] and V[al, b4+2e0] both (they differ by lift sign anyway)
al, b4 = cands[0]
V3 = {a2: V[a2].copy() for a2 in V}
V3[al][b4] *= -1; V3[al][tuple((b4[k]+2)%4 for k in range(4))] *= -1
print("lift-pair flip: deviation = %.2e" % dev(Qof(V3)))
