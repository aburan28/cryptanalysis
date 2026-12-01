from sage.schemes.riemann_surfaces.riemann_surface import RiemannSurface
R.<x,y> = PolynomialRing(QQ)
a = [-31, -22, -17, -6, 3, 8, 15, 26, 33]
f = y^2 - prod(x - t for t in a)
S = RiemannSurface(f, prec=40)
Om = S.riemann_matrix()
import json
rows = [[str(Om[i][j].real()) + "+" + str(Om[i][j].imag()) + "j" for j in range(4)] for i in range(4)]
def Dfun(eps):
    T = set([2*(k+1)-1 if eps[k]==0 else 2*(k+1) for k in range(4)])
    d = QQ(1)
    for i in T:
        for j in set(range(1,10))-T: d *= (a[i-1]-a[j-1])
    return d
P = {str(m): str(((-1)**sum([(m>>k)&1 for k in range(4)])) / Dfun([(m>>k)&1 for k in range(4)])) for m in range(16)}
json.dump({"omega": rows, "P": P, "a": [int(t) for t in a]}, open("g4b_data.json","w"), indent=1)
print("done")
