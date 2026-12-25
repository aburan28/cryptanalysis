# Z4: crater step costs (j-step and Velu point transfer)
import time
p = 2147483647; n = 2147487637
F = GF(p); E = EllipticCurve(F, [-3, 21])
jE = E.j_invariant()
# j-step: roots of Phi_3(jE, X)
gp.eval("ph = polmodular(3)")
gp.eval("q = subst(ph, x, %d)" % int(jE))
t0 = time.time()
for _ in range(20):
    roots = gp.eval("polrootsmod(q, %d)" % p)
dt = (time.time()-t0)/20
print("j-step (Phi_3 root-finding):", round(dt*1000, 2), "ms")
# build one horizontal 3-isogeny: find kernel of order 3 on E
E3 = E.division_polynomial(3)
t0 = time.time()
ker_roots = E3.roots(multiplicities=False)
print("3-torsion x-roots on E:", len(ker_roots))
kx = ker_roots[0]
y2 = kx^3 - 3*kx + 21
y = y2.sqrt()
P3 = E(kx, y)
print("kernel point order:", P3.order())
phi = E.isogeny(P3, codomain=None if False else E)
E2 = phi.codomain()
print("isogenous j:", E2.j_invariant() != jE)
G = E.gens()[0]
t0 = time.time()
for _ in range(100):
    Q = phi(G)
dt = (time.time()-t0)/100
print("Velu point transfer:", round(dt*1e6, 1), "us/point")
# full curve construction cost
t0 = time.time()
phi2 = E.isogeny(P3)
print("isogeny construction:", round((time.time()-t0)*1000, 2), "ms")
