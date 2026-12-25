# Premise for the mod-p transport: in Sage's structure, theta_m/theta_{m0} = zeta_m * (W_S/W_{S0})^{1/4}
# with zeta_m in mu_4 (principal complex 4th root), where S = the partition paired with m by magnitudes.
import numpy as np, itertools as it, json
from fractions import Fraction
d = json.load(open("g4b_data.json"))
tau = np.array([[complex(s.replace(" ","").replace("+-","-")) for s in row] for row in d["omega"]])
a = d["a"]
def theta(c, N=14):
    av = np.array([(c[0]>>i)&1 for i in range(4)], float)/2; bv = np.array([(c[1]>>i)&1 for i in range(4)], float)/2
    grid = np.array(list(it.product(range(-N,N+1), repeat=4)), float)
    Q = np.einsum('ni,ij,nj->n', grid, tau, grid); w = tau @ av; c0 = av @ (tau @ av)
    q = Q + 2.0*(grid @ w) + c0
    return np.sum(np.exp(2j*np.pi*(grid @ bv + av @ bv)) * np.exp(1j*np.pi*q))
even = [(mp,mpp) for mp in range(16) for mpp in range(16) if bin(mp&mpp).count('1')%2==0]
th = {c: theta(c) for c in even}
mx = max(abs(v)**8 for v in th.values())
nz = {c: v for c, v in th.items() if abs(v)**8 > 1e-40*mx}
def Vs(S):
    r = 1
    for i in range(len(S)):
        for j in range(i+1, len(S)): r *= (S[i]-S[j])
    return r
W = {}
for S4 in it.combinations(range(9), 4):
    T = [k for k in range(9) if k not in S4]
    W[S4] = Vs([a[i] for i in S4])*Vs([a[i] for i in T])        # SIGNED integer
# pair by |theta|^4 vs |W| (exact integers vs numerics)
c_est = np.median([abs(v)**4 for v in nz.values()])/np.median([abs(w) for w in W.values()])
pairs = []
used = set()
for c, v in sorted(nz.items(), key=lambda kv: -abs(kv[1])):
    best = min((S for S in W if S not in used), key=lambda S: abs(abs(v)**4 - c_est*abs(W[S])))
    used.add(best); pairs.append((c, best, v))
print("paired %d characteristics" % len(pairs))
# check the SIGN relation theta^4 ~ c*W with ONE common complex c (signed W!): c_m = theta_m^4/W_m should be constant
cs = np.array([v**4/W[S] for c, S, v in pairs])
print("theta^4/W: relative spread %.2e  -> the signed Guàrdia/Vincent sign rule %s" % ((np.abs(cs).max()-np.abs(cs).min())/np.abs(cs).mean(), "HOLDS with one common c" if (np.abs(cs-cs[0])/np.abs(cs[0])).max() < 1e-7 else "FAILS"))
# now zeta_m = (theta_m/theta_m0) / (W_m/W_m0)^{1/4}  should be in mu_4
(c0, S0, v0) = pairs[0]
def root4(z): return np.abs(z)**0.25*np.exp(1j*np.angle(z)/4)
zetas = []
bad = 0
for c, S, v in pairs:
    r = W[S]/W[S0]
    z = (v/v0)/root4(complex(r))
    k = int(np.round(np.angle(z)/(np.pi/4))) % 8          # mu_8 = {e^{i k pi/4}}
    if abs(z - np.exp(1j*k*np.pi/4)) > 1e-6: bad += 1
    zetas.append(k)
print("zeta_m in mu_8 for all pairs: %s (bad = %d); distribution of exponents k (zeta = e^{i k pi/4}): %s" % (bad == 0, bad, {k: zetas.count(k) for k in range(8)}))
json.dump({"pairs": [[list(c), list(S), str(k)] for (c, S, v), k in zip(pairs, zetas)]}, open("transport_pairs_b.json","w"))
