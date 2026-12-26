# E1: ray class group Cl_m(O_K), m = (pi-1), Norm = n
p = 2147483647; n = 2147487637; t = p + 1 - n
D = t*t - 4*p
pol = "x^2 - x + %d" % ((1 - D)//4)
print("K pol:", pol)
gp.eval("K = bnfinit(%s, 1)" % pol)
print("K.cyc:", gp.eval("K.cyc"))
print("K.no:", gp.eval("K.no"))
print("primes above n:", gp.eval("idealprimedec(K, %d)" % n))
print("(D/n) kronecker:", gp.eval("kronecker(%d, %d)" % (D, n)))
# ray class group modulo the prime above n (the ideal (pi-1) has norm n)
print("ray class mod prime above n:")
gp.eval("pr = idealprimedec(K, %d)[1]" % n)
gp.eval("bnr = bnrinit(K, pr, 1)")
print("  bnr.cyc:", gp.eval("bnr.cyc"))
print("  bnr.no:", gp.eval("bnr.no"))
# and modulo the ideal (pi-1) itself
gp.eval("pi = Mod(x, K.nf.pol) + %d" % ((t-1)//2))
gp.eval("m = idealhnf(K, pi - 1)")
print("Norm(pi-1):", gp.eval("idealnorm(K, m)"))
gp.eval("bnr2 = bnrinit(K, m, 1)")
print("  bnr2.cyc:", gp.eval("bnr2.cyc"))
print("  bnr2.no:", gp.eval("bnr2.no"))
