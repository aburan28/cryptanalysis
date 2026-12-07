# E5: E/Q conductor, rank, generators, torsion
E = EllipticCurve(QQ, [-3, 21])
print("E:", E)
print("conductor:", E.conductor())
print("torsion:", E.torsion_subgroup().order())
import time
t0 = time.time()
print("rank (proof=False):", E.rank(proof=False))
print("gens:", E.gens(proof=False))
print("analytic rank:", E.analytic_rank())
print("elapsed", time.time()-t0)
