# E10: quick Neron-Severi / Kum(E x E) check
p = 2147483647
F = GF(p)
E = EllipticCurve(F, [-3, 21])
N = E.cardinality()
print("#E(F_p) =", N, " prime?", is_prime(N))
n = 2147487637
t = p + 1 - N
print("t =", t, " (expected -3989)")
D = t*t - 4*p
print("D =", D, " factor:", gp.eval("factor(%d)" % D))
print("E ordinary?", t % p != 0)
print("j(E) =", E.j_invariant())
