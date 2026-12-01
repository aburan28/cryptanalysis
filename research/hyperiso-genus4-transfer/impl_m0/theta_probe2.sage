from sage.schemes.riemann_surfaces.riemann_surface import RiemannSurface
R.<x,y> = PolynomialRing(QQ); f = y^2 - (x^5 - x + 1)
S = RiemannSurface(f, prec=40); Om = S.riemann_matrix(); g = S.genus
C = ComplexField(40)
Om = matrix(C, [[C(Om[i][j]) for j in range(g)] for i in range(g)])
from itertools import product
def theta(a, b, Om, g, N=8):
    tot = C(0)
    for n in product(range(-N, N+1), repeat=g):
        v = vector(C, [C(n[k]) + C(a[k])/2 for k in range(g)])
        sgn = (-1)**(sum(n[k]*b[k] for k in range(g)))
        tot += sgn*(C(pi)*I*(v*Om*vector(v))).exp()
    return tot
V = {}
for m in range(16):
    a = [(m>>k)&1 for k in range(g)]; b = [(m>>(g+k))&1 for k in range(g)]
    V[(tuple(a),tuple(b))] = theta(a, b, Om, g)
print("odd characteristics (a.b=1) should vanish:")
for (a,b),v in sorted(V.items()):
    odd = sum(x*y for x,y in zip(a,b))%2
    if odd: print("  odd", a, b, "-> %.3e"%abs(v))
print("even values:")
for (a,b),v in sorted(V.items()):
    if sum(x*y for x,y in zip(a,b))%2==0: print("  even", a, b, v)
