# DECISIVE: are sign flips of individual level-(2,2) constants free theta-structure changes,
# or do they break the Riemann relations?  Take the TRUE constants of curve 1 (valid state),
# flip one/more signs, recompute Q = sum_al V[al,b], check relations (3).
import numpy as np, itertools as it, json
d = json.load(open("g4_data.json"))
tau = np.array([[complex(s.replace(" ","").replace("+-","-")) for s in row] for row in d["omega"]])
def th(a, b, tau, N=12):
    a = np.asarray(a, float); b = np.asarray(b, float)
    grid = np.array(list(it.product(range(-N,N+1), repeat=4)), dtype=float)
    Q = np.einsum('ni,ij,nj->n', grid, tau, grid)
    w = tau @ a; c0 = a @ (tau @ a)
    q = Q + 2.0*(grid @ w) + c0
    return np.sum(np.exp(2j*np.pi*(grid @ b + a @ b)) * np.exp(1j*np.pi*q))
half = lambda m: np.array([(m>>i)&1 for i in range(4)], float)/2
zero4 = np.zeros(4)
# true level-(2,2) constants at tau (lifted: b in (Z/4)^4, b/2 not reduced)
def Vtrue(al, b4):
    return th(half(al), np.array(b4,float)/2, tau)
def Qof(Vf):
    Q = np.zeros((4,4,4,4), dtype=complex)
    for b in it.product(range(4), repeat=4):
        Q[b] = sum(Vf(al, b) for al in range(16))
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
    ip = tuple((m[dd]-i[dd])%4 for dd in range(4)); jp = tuple((m[dd]-j[dd])%4 for dd in range(4))
    kp = tuple((m[dd]-k[dd])%4 for dd in range(4)); lp = tuple((m[dd]-l[dd])%4 for dd in range(4))
    inst.append((i,j,k,l,ip,jp,kp,lp,chi))
def relation_dev(Q):
    worst = 0
    for i,j,k,l,ip,jp,kp,lp,chi in inst:
        lhs = S(Q,i,j,chi)*S(Q,k,l,chi); rhs = S(Q,ip,jp,chi)*S(Q,kp,lp,chi)
        if abs(lhs) > 1e-6: worst = max(worst, abs(lhs-rhs)/abs(lhs))
    return worst
Q0 = Qof(Vtrue)
print("true state: relation deviation = %.2e  (must be ~1e-12)" % relation_dev(Q0))
# flip ONE even-nonzero constant (alpha=0, beta with (alpha.beta) even and V != 0): choose (al, b4)
cands = []
for al in range(16):
    for b4 in it.product(range(4), repeat=4):
        b2 = tuple((b4[k]%2) for k in range(4))
        if bin(al & sum(b2[k]<<k for k in range(4))).count('1')%2 == 0 and abs(Vtrue(al,b4)) > 1e-6:
            cands.append((al,b4))
print("flippable even-nonzero (al,b4) pairs:", len(cands))
for trial in range(3):
    al, b4 = cands[10*trial]
    def Vflipped(a2, b2):
        v = Vtrue(a2, b2)
        if a2 == al and b2 == b4: return -v
        return v
    Qf = Qof(Vflipped)
    print("flip (al=%d, b4=%s): relation deviation = %.2e  -> %s" % (
        al, b4, relation_dev(Qf), "FREE (structure change)" if relation_dev(Qf) < 1e-8 else "CONSTRAINED (breaks relations)"))
# also flip a whole pair (al,b4) and (al, b4+2e) (lift-consistent flip)
al, b4 = cands[0]
def Vflip2(a2, b2):
    v = Vtrue(a2,b2)
    if a2 == al and (b2 == b4 or b2 == tuple((b4[k]+2)%4 for k in range(4))): return -v
    return v
print("lift-consistent double flip: deviation = %.2e" % relation_dev(Qof(Vflip2)))
# and multiply by i (mu_4 flip)
def Vflipi(a2, b2):
    v = Vtrue(a2,b2)
    if a2 == al and b2 == b4: return 1j*v
    return v
print("i-flip of one constant: deviation = %.2e" % relation_dev(Qof(Vflipi)))
