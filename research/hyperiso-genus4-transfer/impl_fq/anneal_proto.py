# Annealing prototype for the START sign solver, over C with known ground truth (curve 1).
# Unknowns: zeta_S in mu_4 for the 126 nonzero even level-(2,2) constants (candidates zeta*trueV).
# Energy: sum of squared Riemann-relation violations (C-R eq. (3), level 4, z=0) on Q = sum_al V.
# Truth: all zeta = 1 (energy ~ 0). Any other zero = another valid structure (also acceptable).
import numpy as np, itertools as it, json, sys
d = json.load(open("../impl_m3/g4_data.json"))
tau = np.array([[complex(s.replace(" ","").replace("+-","-")) for s in row] for row in d["omega"]])
N = 12
grid = np.array(list(it.product(range(-N,N+1), repeat=4)), dtype=float)
Qg = np.einsum('ni,ij,nj->n', grid, tau, grid)
# all lifted V[al, b4] (b4 in (Z/4)^4, b/2 NOT reduced), vectorized per al
Vtrue = np.zeros((16, 256), dtype=complex)
B4 = list(it.product(range(4), repeat=4))
b4arr = np.array(B4, float)/2
for al in range(16):
    a = np.array([(al>>i)&1 for i in range(4)], float)/2
    w = tau @ a; c0 = a @ (tau @ a)
    q = Qg + 2.0*(grid @ w) + c0
    e = np.exp(1j*np.pi*q)
    for k4, b4 in enumerate(B4):
        Vtrue[al, k4] = np.sum(np.exp(2j*np.pi*(grid @ (b4arr[k4]) + a @ (b4arr[k4]))) * e)
# which entries are "free" (nonzero even): index (al, k4) with parity(al, b4 mod 2) even and V != 0
b2of = np.array([sum((b4[k]%2)<<k for k in range(4)) for b4 in B4])
free = []
for al in range(16):
    for k4 in range(256):
        if bin(al & b2of[k4]).count('1')%2 == 0 and abs(Vtrue[al,k4]) > 1e-7*np.max(np.abs(Vtrue)):
            free.append((al,k4))
print("free (nonzero even lifted) entries: %d" % len(free))
# Q = sum over al of V[al, k4]
def Qof(zeta):   # zeta: complex array over free entries
    V = Vtrue.copy()
    for j,(al,k4) in enumerate(free): V[al,k4] *= zeta[j]
    return V.sum(axis=0)          # 256-vector indexed by k4
# relation instances
rng0 = np.random.default_rng(9)
T2 = [2*x for x in range(16)]     # t in {0,2}^4 -- encode as ints base4? need tuple adds mod 4
def add4(x, y):  # x,y ints encoding base-4 digits (digit k = coord k, LSB)
    s = 0
    for k in range(4): s += ((x//(4**k) + y//(4**k)) % 4) * 4**k
    return s
def enc(b4): return sum(b4[k]*4**k for k in range(4))
T2enc = [enc([2*((t>>k)&1) for k in range(4)]) for t in range(16)]
inst = []
for _ in range(50):
    m = rng0.integers(0,256); i = int(rng0.integers(0,256)); j = int(rng0.integers(0,256)); k = int(rng0.integers(0,256))
    l = (2*m - i - j - k) % 256   # WRONG: base-4 arithmetic, not mod 256 int arithmetic. redo properly:
    # do it digit-wise
    def digits(x): return [(x//(4**k))%4 for k in range(4)]
    md, idd, jd, kd = digits(m), digits(i), digits(j), digits(k)
    ld = [(2*md[dd]-idd[dd]-jd[dd]-kd[dd])%4 for dd in range(4)]
    l = enc(ld)
    chi = [int(x) for x in rng0.integers(0,2,4)]
    ipd = [(md[dd]-idd[dd])%4 for dd in range(4)]; jpd = [(md[dd]-jd[dd])%4 for dd in range(4)]
    kpd = [(md[dd]-kd[dd])%4 for dd in range(4)]; lpd = [(md[dd]-ld[dd])%4 for dd in range(4)]
    inst.append((i, j, k, l, enc(ipd), enc(jpd), enc(kpd), enc(lpd), chi))
def Ssum(Q, i, j, chi):
    tot = 0j
    for t, te in enumerate(T2enc):
        sgn = (-1)**sum(((te//(4**k))%4)//2 * chi[k] for k in range(4))   # t digit is 0 or 2; chi*(t/2)
        tot += sgn * Q[add4(i, te)] * Q[add4(j, te)]
    return tot
def energy(Q):
    E = 0.0
    for i,j,k,l,ip,jp,kp,lp,chi in inst:
        lhs = Ssum(Q,i,j,chi)*Ssum(Q,k,l,chi); rhs = Ssum(Q,ip,jp,chi)*Ssum(Q,kp,lp,chi)
        E += abs(lhs-rhs)**2
    return E
Q0 = Qof(np.ones(len(free), dtype=complex))
E0 = energy(Q0)
scale = max(abs(Ssum(Q0,i,j,c))**2 for i,j,k,l,ip,jp,kp,lp,c in inst for _ in [0])
print("truth energy (should be ~0): %.3e (scale %.3e)" % (E0, scale))
# annealing
rng = np.random.default_rng(1)
best = None
for restart in range(4):
    zeta = np.exp(1j*(np.pi/2)*rng.integers(0,4,len(free))).astype(complex)
    E = energy(Qof(zeta))/scale
    T = 1e-2
    for step in range(6000):
        prop = zeta.copy()
        nmut = 1 if rng.random() < 0.7 else 3
        for _ in range(nmut):
            idx = rng.integers(0, len(free))
            prop[idx] *= np.exp(1j*(np.pi/2)*int(rng.integers(1,4)))
        Ep = energy(Qof(prop))/scale
        if Ep < E or rng.random() < np.exp((E-Ep)/T):
            zeta, E = prop, Ep
        T *= 0.999
        if E < 1e-16: break
    print("restart %d: final energy %.3e" % (restart, E))
    if best is None or E < best[0]: best = (E, zeta.copy())
    if best[0] < 1e-16: break
print("best energy: %.3e" % best[0])
if best[0] < 1e-10:
    z = best[1]
    frac = {str(round(c.real,3))+'+'+str(round(c.imag,3)): int((np.angle(c)/(np.pi/2)).round())%4 for c in np.unique(z)}
    print("SOLVED; zeta class counts (0=truth):", {v: int((np.angle(z)/(np.pi/2)).round().astype(int) % 4 == v).sum() for v in [0,1,2,3]})
