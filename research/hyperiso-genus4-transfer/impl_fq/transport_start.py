# Transport the (complex, Sage-structure) start of curve 1 to F_{19^2} and certify it.
# theta_m / theta_{m0} = zeta_m * (W_S / W_{S0})^{1/4},  zeta_m in mu_8 (observed over C);
# over F_p: fix a 4th root rho_p in F_{p^2} of each prime p | W and of -1, and set
# (W_S/W_{S0})^{1/4} := prod rho_p^{e_{S,p}}  (exact prime factorization) - a consistent place.
import sys, json, itertools as it
from fractions import Fraction
sys.path.insert(0, "/Volumes/SSD990/llm/tmp/opencode/hyperiso/impl_fq/core")
import field, theta_maps as T, riemann as R, schottky as SCH
P = 19
F = field.Fq2Field(P)
pairs = json.load(open("../impl_m3/transport_pairs.json"))["pairs"]
d = json.load(open("../impl_m3/g4_data.json")); a = d["a"]
def Vs(S):
    r = 1
    for i in range(len(S)):
        for j in range(i+1, len(S)): r *= (S[i]-S[j])
    return r
def W_of(S4):
    Tt = [k for k in range(9) if k not in S4]
    return Vs([a[i] for i in S4])*Vs([a[i] for i in Tt])
# prime factorization of all W's (signed)
def factor(n):
    n = abs(n); f = {}
    p = 2
    while p*p <= n:
        while n % p == 0: f[p] = f.get(p,0)+1; n //= p
        p += 1
    if n > 1: f[n] = f.get(n,0)+1
    return f
# reference pair m0 = pairs[0]
(c0, S0, z0) = pairs[0]; S0 = tuple(S0); W0 = W_of(S0)
f0 = factor(W0); sign0 = 1 if W0 > 0 else -1
# choose roots: for each prime and for -1
rho = {}
def root4(x_int):
    x = F.from_int(x_int % P)
    rts = F.all_roots4(x)
    assert rts, "no 4th root in F_{q^2} for %d" % x_int
    return rts[0]
primes = set()
for (c, S, z) in pairs:
    primes |= set(factor(W_of(tuple(S))).keys())
primes |= set(f0.keys())
for p in primes: rho[p] = root4(p)
rho[-1] = F.zeta8()              # zeta8^4 = -1, so zeta8 IS a 4th root of -1
zeta8 = F.zeta8()
V16 = [[F.zero for _ in range(16)] for _ in range(16)]
for (c, part, z) in pairs:
    al, be = c; S = tuple(part)
    W = W_of(S); f = factor(W); sgn = 1 if W > 0 else -1
    # exponent vector relative to the reference
    exps = {}
    for p in set(f)|set(f0): exps[p] = f.get(p,0) - f0.get(p,0)
    val = zeta8**int(z)                 # zeta_m (in mu_8)
    for p, e in exps.items():
        if e >= 0: val = val * rho[p]**e
        else: val = val * rho[p].inverse()**(-e)
    s = sgn*sign0                      # sign of W/W0
    if s < 0: val = val * rho[-1]
    V16[al][be] = val
# odd characteristics vanish; the 10 vanishing even are not in pairs -> already zero
n_nonzero = sum(1 for al in range(16) for be in range(16) if V16[al][be] != 0)
print("nonzero constants in the transported state: %d (expect 126)" % n_nonzero)
# certificate 1: Riemann relations (correct characters)
Q = T.Q_from_V16(V16)
res = R.check(Q, R.random_instances(7, 300) + R.fixed_instances()) if hasattr(R, "check") else None
print("riemann module API:", [n for n in dir(R) if not n.startswith("_")][:20])
summ = R.checker(Q, R.random_instances(7, 400) + R.fixed_instances())
print("CERTIFICATE 1 (Riemann relations, F_{19^2}): %d instances, %d degenerate, %d violations" % (summ["n_instances"], summ["n_degenerate"], summ["n_violations"]))
J, p1, p2, p3 = SCH.J_of(V16)
print("CERTIFICATE 2 (Igusa J at the hyperelliptic start): J == 0 ? %s   (|pi| nonzero: %s)" % (J == 0, [p != 0 for p in (p1,p2,p3)]))
n_even, n_van, van = SCH.mumford_poor_report(V16)
print("Mumford-Poor: %d even constants, %d vanishing (expect 10)" % (n_even, n_van))
# sanity: magnitudes vs Thomae over F_19: theta_m^4 / theta_m0^4 == W_S/W_S0 in F_19 ?
(c0, S0, z0) = pairs[0]; al0, be0 = c0; W0 = W_of(tuple(S0)) % P
ok = True
for (c, part, z) in pairs[1:]:
    al, be = c
    lhs = V16[al][be]**4 / V16[al0][be0]**4
    rhs = F.from_int((W_of(tuple(part)) % P) * pow(int(W0), P-2, P) % P)
    if lhs != rhs: ok = False; break
print("theta^4 ratios reproduce W ratios mod 19 exactly:", ok)
import pickle; pickle.dump({"V16": V16, "Q": Q}, open("start_F19.pkl","wb"))
