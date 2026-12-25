# Validate Guardia/Thomae Thm 4.2 for genus 4: for each 5+5 partition S of the 10 branch points
# (9 finite + infinity), the nonzero even theta constants satisfy
#     |theta[m_S]|^8  proportional to  V(S) * V(S^c),
# V = Vandermonde of the finite points of each side. Test: the MULTISET of 126 numerical |theta|^8
# must be proportional to the MULTISET of 126 exact integer products V(S)V(S^c)  (sorted-list test).
import numpy as np, itertools, json
from fractions import Fraction
d = json.load(open("g4_data.json"))
tau = np.array([[complex(s.replace(" ","").replace("+-","-")) for s in row] for row in d["omega"]])
a = d["a"]                      # 9 finite branch points (integers); 10th is infinity
def theta(c, tau, N=12):
    av = np.array([(c[0]>>i)&1 for i in range(4)], dtype=float)/2.0
    bv = np.array([(c[1]>>i)&1 for i in range(4)], dtype=float)/2.0
    grid = np.array(list(itertools.product(range(-N,N+1), repeat=4)), dtype=float)
    Q = np.einsum('ni,ij,nj->n', grid, tau, grid)
    w = tau @ av; c0 = av @ (tau @ av)
    q = Q + 2.0*(grid @ w) + c0
    return np.sum(np.exp(2j*np.pi*(grid @ bv + av @ bv)) * np.exp(1j*np.pi*q))
even_chars = [(mp,mpp) for mp in range(16) for mpp in range(16) if bin(mp&mpp).count('1')%2==0]
vals = sorted(abs(theta(c,tau))**8 for c in even_chars)
nz = [v for v in vals if v > 1e-50*vals[-1]]
print("even constants: %d total, %d nonzero (expect 126 nonzero, 10 vanishing)" % (len(vals), len(nz)));
import sys
# 126 partitions: choose 4 of the 9 finite points to join infinity
def V(S):
    r = 1
    for i in range(len(S)):
        for j in range(i+1, len(S)): r *= (S[i]-S[j])
    return abs(r)
prods = []
for S4 in itertools.combinations(range(9), 4):
    S = list(S4)                    # side A = S4 (4 finite) + infinity
    T = [i for i in range(9) if i not in S4]   # side B = 5 finite
    prods.append((V([a[i] for i in S]) * V([a[i] for i in T]))**2)
prods = sorted(prods)
print("partitions: %d ; V-products range %.3e..%.3e" % (len(prods), prods[0], prods[-1]))
# sorted-list proportionality
import math
rat = [nz[k]/prods[k] for k in range(126)]
print("sorted ratio |theta|^8 / Vprod: min %.6e  max %.6e   spread = %.4f" % (min(rat), max(rat), max(rat)/min(rat)-1))
print("VERDICT:", "MULTISET MATCH - Guardia Thm 4.2 VALIDATED for g=4" if max(rat)/min(rat)-1 < 1e-6 else "NO match")
