# Correct parametrization: 126 BASE constants (alpha, beta in (Z/2)^4, even, nonzero);
# lifted entries are DETERMINED by V[al, b4+2k] = (-1)^{al.k} V[al, b4].
import numpy as np, itertools as it, json
exec(open("_head.py").read())   # Vtrue (16,256), B4, b2of
b2of = np.array([sum(((k4//(4**k))%4)%2*(2**k) for k in range(4)) for k4 in range(256)])
# base entries: (al, k4) with b4 = k4 mod 2 (digits 0/1), even parity, nonzero
base = []
for al in range(16):
    for k4 in range(256):
        if all((k4//(4**k))%4 in (0,1) for k in range(4)):     # b4 digits in {0,1}
            if bin(al & b2of[k4]).count('1')%2 == 0 and abs(Vtrue[al,k4]) > 1e-7*np.max(np.abs(Vtrue)):
                base.append((al,k4))
print("base constants:", len(base))
def add4(x, y):
    s = 0
    for k in range(4): s += ((x//(4**k) + y//(4**k)) % 4) * 4**k
    return s
def enc(b4): return sum(b4[k]*4**k for k in range(4))
T2enc = [enc([2*((t>>k)&1) for k in range(4)]) for t in range(16)]
# build lifted V from base values zeta (multiplied on true magnitudes)
basemap = {(al, k4): j for j, (al, k4) in enumerate(base)}
def Qof(zeta):
    V = np.zeros((16,256), dtype=complex)
    for (al, k4) in base:
        val = Vtrue[al,k4]*zeta[basemap[(al,k4)]]
        # fill all lifts of this base entry: b4 + 2k for k in {0,1}^4
        for kk in range(16):
            lift = enc([ (k4//(4**dd))%4 + 2*((kk>>dd)&1) for dd in range(4)])
            sgn = (-1)**bin(al & kk).count('1')
            V[al, lift] = val*sgn
    return V.sum(axis=0)
rng0 = np.random.default_rng(9)
def digits(x): return [(x//(4**k))%4 for k in range(4)]
inst = []
for _ in range(50):
    m = int(rng0.integers(0,256)); i = int(rng0.integers(0,256)); j = int(rng0.integers(0,256)); k = int(rng0.integers(0,256))
    md, idd, jd, kd = digits(m), digits(i), digits(j), digits(k)
    ld = [(2*md[dd]-idd[dd]-jd[dd]-kd[dd])%4 for dd in range(4)]; l = enc(ld)
    chi = [int(x) for x in rng0.integers(0,2,4)]
    inst.append((i,j,k,l, enc([(md[dd]-idd[dd])%4 for dd in range(4)]), enc([(md[dd]-jd[dd])%4 for dd in range(4)]),
                 enc([(md[dd]-kd[dd])%4 for dd in range(4)]), enc([(md[dd]-ld[dd])%4 for dd in range(4)]), chi))
def Ssum(Q, i, j, chi):
    tot = 0j
    for te in T2enc:
        sgn = (-1)**sum((((te//(4**k))%4)//2)*chi[k] for k in range(4))
        tot += sgn*Q[add4(i,te)]*Q[add4(j,te)]
    return tot
def energy(Q):
    E = 0.0
    for i,j,k,l,ip,jp,kp,lp,chi in inst:
        lhs = Ssum(Q,i,j,chi)*Ssum(Q,k,l,chi); rhs = Ssum(Q,ip,jp,chi)*Ssum(Q,kp,lp,chi)
        E += abs(lhs-rhs)**2
    return E
Q0 = Qof(np.ones(len(base), dtype=complex))
scale = np.mean([abs(Ssum(Q0,i,j,c))**2 for i,j,k,l,ip,jp,kp,lp,c in inst])
print("truth energy: %.3e (scale %.3e)" % (energy(Q0)/scale, scale))
rng = np.random.default_rng(2)
bestE, bestZ = 1e9, None
for restart in range(6):
    zeta = np.exp(1j*(np.pi/2)*rng.integers(0,4,len(base)))
    E = energy(Qof(zeta))/scale
    T = 3e-1
    for step in range(40000):
        prop = zeta.copy()
        nmut = 1 if rng.random() < 0.8 else 4
        for _ in range(nmut):
            prop[rng.integers(0,len(base))] *= np.exp(1j*(np.pi/2)*int(rng.integers(1,4)))
        Ep = energy(Qof(prop))/scale
        if Ep < E or rng.random() < np.exp((E-Ep)/max(T,1e-12)):
            zeta, E = prop, Ep
        T *= 0.9995
        if E < 1e-14: break
    print("restart %d: energy %.3e" % (restart, E))
    if E < bestE: bestE, bestZ = E, zeta.copy()
    if bestE < 1e-14: break
print("best: %.3e -> %s" % (bestE, "SOLVED" if bestE < 1e-10 else "NOT SOLVED"))
