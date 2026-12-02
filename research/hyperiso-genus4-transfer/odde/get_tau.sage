import json, sys
# usage: sage get_tau.sage "coeffs_low_to_high" out.json
cf = [int(c) for c in sys.argv[1].split(",")]
outf = sys.argv[2]
R.<x> = QQ[]
f = sum(cf[i]*x^i for i in range(len(cf)))
C = HyperellipticCurve(f)
S = C.riemann_surface(prec=150)
M = S.riemann_matrix()
json.dump({"f": cf, "tau": [[repr(M[i,j]) for j in range(2)] for i in range(2)]}, open(outf,"w"))
print("wrote", outf)
