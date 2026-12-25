# CORRECTED flip test: flip the ENTIRE LIFT ORBIT of one base constant (lift-consistent),
# i.e. V[al, b4+2k] *= zeta for all k in {0,1}^4 (zeta in mu_4). Check Riemann relations.
import numpy as np, itertools as it, json
exec(open("flip_test2.py").read().split("cands = []")[0])   # V (16x256x.. arrays), Qof, T2, S, inst, dev, Q0
print("true state deviation: %.2e" % dev(Q0))
def enc(b): return sum(b[k]*4**k for k in range(4))
def digs(k4): return [(k4//(4**k))%4 for k in range(4)]
# pick base entries (digits 0/1, even, nonzero)
base = []
for al in range(16):
    for k4 in range(256):
        d = digs(k4)
        if all(x in (0,1) for x in d):
            b2 = sum(d[k]<<k for k in range(4))
            if bin(al & b2).count('1')%2 == 0 and abs(V[al][tuple(d)]) > 1e-7*np.max(np.abs(V[al])):
                base.append((al, k4))
print("base constants: %d" % len(base))
rng = np.random.default_rng(3)
for trial in range(6):
    al, k4 = base[int(rng.integers(0, len(base)))]
    zeta = [1,-1,1j,-1j][trial % 4]
    V2 = {a2: V[a2].copy() for a2 in V}
    for kk in range(16):
        d = digs(k4)
        lift = enc([(d[dd] + 2*((kk>>dd)&1)) % 4 for dd in range(4)])
        V2[al][tuple(digs(lift))] *= zeta
    dv = dev(Qof(V2))
    print("orbit-flip base (al=%d,k4=%d) by zeta=%s : deviation %.2e -> %s" % (
        al, k4, str(zeta), dv, "FREE" if dv < 1e-8 else "CONSTRAINED"))
