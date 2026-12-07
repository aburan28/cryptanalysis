from sage.schemes.riemann_surfaces.riemann_surface import RiemannSurface
R.<x,y> = PolynomialRing(QQ)
f = y^2 - (x^5 - x + 1)
S = RiemannSurface(f, prec=30)
print("genus", S.genus)
Om = S.riemann_matrix()
print(Om)
print("Im:", [[Om[i][j].imag().n(5) for j in range(2)] for i in range(2)])
