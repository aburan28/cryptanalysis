from sage.schemes.riemann_surfaces.riemann_surface import RiemannSurface
R.<x, y> = PolynomialRing(QQ)
a = [-14, -32/23, -2/3, 0, 1, 8/3, -4, -16/9, 16]
f = y^2 - prod(x - t for t in a)
S = RiemannSurface(f, prec=40)
print("genus", S.genus)
Om = S.riemann_matrix()
import json
rows = [[str(Om[i][j].real()) + "+" + str(Om[i][j].imag()) + "j" for j in range(4)] for i in range(4)]
json.dump({"omega": rows, "a": [str(t) for t in a]}, open("Hprime_data.json", "w"), indent=1)
print("done")
