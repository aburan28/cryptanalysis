from sage.schemes.riemann_surfaces.riemann_surface import RiemannSurface
R.<x,y> = PolynomialRing(QQ)
a = [-13, -9, -4, -1, 2, 5, 11, 14, 20]     # 9 finite branch points; 10th is infinity
f = y^2 - prod(x - t for t in a)
S = RiemannSurface(f, prec=40)
print("genus", S.genus)
Om = S.riemann_matrix()
import json
rows = [[str(Om[i][j].real()) + "+" + str(Om[i][j].imag()) + "j" for j in range(4)] for i in range(4)]
# Thomae dictionary (g=4, theory_t1 FORMULAS.md 1.3): T_eps = {2k-1 if eps_k=0 else 2k}
def Dfun(eps):
    T = set([2*(k+1)-1 if eps[k]==0 else 2*(k+1) for k in range(4)])
    d = QQ(1)
    for i in T:
        for j in set(range(1,10))-T: d *= (a[i-1]-a[j-1])
    return d
P = {}
for m in range(16):
    eps = [(m>>k)&1 for k in range(4)]
    P[m] = str(((-1)**sum(eps)) / Dfun(eps))     # exact rational
json.dump({"omega": rows, "P": P, "a": [int(t) for t in a]}, open("g4_data.json","w"), indent=1)
# quick PD check of Im
Im = matrix(RR, [[RR(Om[i][j].imag()) for j in range(4)] for i in range(4)])
print("Im eigenvalues:", sorted(Im.eigenvalues()))
