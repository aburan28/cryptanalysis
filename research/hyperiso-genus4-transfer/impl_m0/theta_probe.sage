from sage.schemes.riemann_surfaces.riemann_surface import RiemannSurface
R.<x,y> = PolynomialRing(QQ); f = y^2 - (x^5 - x + 1)
S = RiemannSurface(f, prec=40); Om = S.riemann_matrix(); g = S.genus
print("genus", g)
C = ComplexField(40)
Om = matrix(C, [[C(Om[i][j]) for j in range(g)] for i in range(g)])
def theta(eps, Om, g, N=8):
    # eps in (Z/2)^g as list of 0/1 ; theta[eps/2;0](0|Om)
    tot = C(0)
    from itertools import product
    for n in product(range(-N, N+1), repeat=g):
        v = vector(C, [C(n[k]) + C(eps[k])/2 for k in range(g)])
        arg = (v*Om*vector(v))   # v^T Om v (no transpose needed for row*Om*col)
        val = (C(pi)*I*arg).exp()
        tot += val
    return tot
vals = {}
for m in range(2^g):
    eps = [(m>>k)&1 for k in range(g)]
    vals[m] = theta(eps, Om, g)
    print(eps, vals[m])
print("---- candidate relations (normalised by vals[0]) ----")
a0 = vals[0]
print("squares:", [(vals[m]/a0)^2 for m in range(2^g)])
print("sum of squares of others minus square of first:", sum((vals[m]/a0)^2 for m in range(1,2^g)) - 1)
print("fourth powers:", [(vals[m]/a0)^4 for m in range(2^g)])
print("sum of 4th powers of others minus 4th of first:", sum((vals[m]/a0)^4 for m in range(1,2^g)) - 1)
