# Z4 fixed: crater step costs (kernel polynomial; E[3](F_p) trivial since 3 nmid n)
import time
p = 2147483647; n = 2147487637
F = GF(p); E = EllipticCurve(F, [-3, 21])
jE = E.j_invariant()
gp.eval("ph = polmodular(3)")
gp.eval("q = subst(ph, x, %d)" % int(jE))
t0 = time.time()
for _ in range(20):
    gp.eval("polrootsmod(q, %d)" % p)
print("j-step (Phi_3 root-finding):", round((time.time()-t0)/20*1000, 2), "ms")
print("3 | n?", n % 3 == 0, "(E[3](F_p) trivial; kernels are Galois-stable, not pointwise rational)")
R = F['x']; xr = R.gen()
E3 = E.division_polynomial(3)
kxs = [r for r, m in E3.roots()]
print("3-torsion x-roots over F_p:", len(kxs))
t_build = None; ok = False
for kx in kxs:
    try:
        phi = E.isogeny(xr - kx, codomain=None)
        E2 = phi.codomain()
        G = E.gens()[0]
        t0 = time.time()
        for _ in range(100):
            Q = phi(G)
        dt = (time.time()-t0)/100
        print("Velu point transfer:", round(dt*1e6, 1), "us/point")
        print("target j differs:", E2.j_invariant() != jE)
        ok = True
        break
    except Exception as e:
        pass
if not ok: print("no kernel polynomial worked; record")
