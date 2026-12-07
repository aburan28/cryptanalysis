# E1: ray class group Cl_m(O_K), m = (pi-1), Norm = n
p = 2147483647; n = 2147487637; t = p + 1 - n
D = t*t - 4*p
print("t =", t, " D =", D)
print("factor(D) =", gp.eval("factor(%d)" % D))
# K = Q(sqrt(D)), D = 1 mod 4 -> O_K = Z[(1+sqrt(D))/2]
print("D mod 4 =", D % 4)
# fundamental disc and conductor of Z[pi]
print("coredisc:", gp.eval("qfbclassno(%d)" % D))
print("quadclassunit(D):", gp.eval("quadclassunit(%d)" % D))
# build bnf for K
pol = "x^2 - x + %d" % ((1 - D)//4)
print("K pol:", pol)
print(gp.eval("K = bnfinit(%s, 1); K.cyc, K.no" % pol))
# the ideal (pi - 1) has norm n; find the prime above n
# pi = (t + sqrt(D))/2; in the polynomial model x = (1+sqrt(D))/2,
# pi = t + (x - 1/2)*? -- compute directly: sqrt(D) = 2x - 1, pi = (t + 2x - 1)/2
# t odd -> pi = (t-1)/2 + x  (integer)
print("pi in terms of generator x:", "(t-1)/2 + x with t =", t)
print(gp.eval('K = bnfinit(%s, 1); ideal = idealprimedec(K, %d); #ideal, [ideal[i].f, ideal[i].p ~ ]' % (pol, n)))
# ray class group modulo the prime above n
print(gp.eval('K = bnfinit(%s, 1); pr = idealprimedec(K, %d)[1]; bnr = bnrinit(K, pr, 1); bnr.cyc, bnr.no' % (pol, n)))
# also: ray class group mod the ideal (pi-1) generated directly
print(gp.eval('K = bnfinit(%s, 1); x = Mod(x, K.nf.pol); pi = %d + x; m = idealhnf(K, pi - 1); nrm = idealnorm(K, m); print("Norm(pi-1) = ", nrm); bnr = bnrinit(K, m, 1); bnr.cyc, bnr.no' % (pol, (t-1)//2)))
