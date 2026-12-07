# E7: j(E), #E(F_p)=n, gcd(n,p-1), power-residue setup
p = 2147483647; n = 2147487637
F = GF(p)
E = EllipticCurve(F, [-3, 21])
j = E.j_invariant()
print("j(E) =", j, " special?", j in [0, 1728])
print("#E =", E.cardinality(), " == n?", E.cardinality() == n)
print("gcd(n, p-1) =", gcd(n, p-1))
# density of the power-residue smooth set: x^((p-1)/q) residues for small q | p-1
print("factor(p-1):", gp.eval("factor(%d)" % (p-1)))
# quadratic-residue density among x-coordinates (baseline)
import random
random.seed(31)
cnt = 0; tot = 0
for _ in range(2000):
    x = random.randrange(p)
    v = (x^3 - 3*x + 21) % p
    if v == 0: continue
    tot += 1
    if kronecker(v, p) == 1: cnt += 1
print("QR density among x-coords:", cnt, "/", tot, "=", float(cnt)/tot)
