# Are the theta^4 given by SIGNED Vandermondes with NO extra per-characteristic sign?
# theta[m_S]^4 = c * Vs(S) * Vs(S^c)  for a COMMON complex c, where
# Vs(S) = prod_{i<j in S} (a_i - a_j) with points ordered by index (SIGNED integer).
# The correspondence m_S <-> partition is recovered from the (validated) sorted multiset match.
import numpy as np, itertools, json
d = json.load(open("g4_data.json"))
tau = np.array([[complex(s.replace(" ","").replace("+-","-")) for s in row] for row in d["omega"]])
a = d["a"]
def theta(c, N=12):
    av = np.array([(c[0]>>i)&1 for i in range(4)], dtype=float)/2.0
    bv = np.array([(c[1]>>i)&1 for i in range(4)], dtype=float)/2.0
    grid = np.array(list(itertools.product(range(-N,N+1), repeat=4)), dtype=float)
    Q = np.einsum('ni,ij,nj->n', grid, tau, grid)
    w = tau @ av; c0 = av @ (tau @ av)
    q = Q + 2.0*(grid @ w) + c0
    return np.sum(np.exp(2j*np.pi*(grid @ bv + av @ bv)) * np.exp(1j*np.pi*q))
even_chars = [(mp,mpp) for mp in range(16) for mpp in range(16) if bin(mp&mpp).count('1')%2==0]
th = {c: theta(c) for c in even_chars}
nz = sorted(((abs(th[c])**4, c) for c in even_chars if abs(th[c])**8 > 1e-50*max(abs(th[d])**8 for d in even_chars)))
def Vs(S):
    r = 1
    for i in range(len(S)):
        for j in range(i+1, len(S)): r *= (S[i]-S[j])
    return r
parts = sorted(((abs(Vs([a[i] for i in S4]) * Vs([a[i] for i in [k for k in range(9) if k not in S4]])), S4)
                for S4 in itertools.combinations(range(9), 4)))
print("correspondence via sorted match: %d theta-values, %d partitions" % (len(nz), len(parts)))
# pair k-th smallest theta^4 with k-th smallest |V*V|; then check the SIGNED ratio is constant
rats = []
for (v4, c), (vv, S4) in zip(nz, parts):
    T = [k for k in range(9) if k not in S4]
    sv = Vs([a[i] for i in S4]) * Vs([a[i] for i in T])
    rats.append(th[c]**4 / sv)
rats = np.array(rats)
print("signed ratios: |ratio| spread = %.3e ; phase spread = %.3e rad" % (
    (np.abs(rats).max()-np.abs(rats).min())/np.abs(rats).mean(),
    np.abs(np.angle(rats/rats[0])).max()))
print("sample signed ratios:", ["%.3e%+.3ei" % (r.real, r.imag) for r in rats[:4]])
# if not constant: how many distinct signs relative to the best constant?
mrat = rats.mean()
sgn = np.sign(np.real(rats/mrat))
print("sign pattern (relative to mean):", "".join("+" if s>0 else "-" for s in sgn.astype(int)))
