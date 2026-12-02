import json, sys
# deg-6 curve y^2 = prod(x - e_i); usage: sage get_tau6.sage "e1,e2,...,e6" out.json
es = [int(c) for c in sys.argv[1].split(",")]
outf = sys.argv[2]
R.<x> = QQ[]
f = prod([x - e for e in es])
C = HyperellipticCurve(f)
S = C.riemann_surface(prec=200)
M = S.riemann_matrix()
json.dump({"e": es, "tau": [[repr(M[i,j]) for j in range(2)] for i in range(2)]}, open(outf,"w"))
print("wrote", outf, "roots", es)
