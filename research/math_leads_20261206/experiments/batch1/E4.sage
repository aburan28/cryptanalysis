# E4: embedding spectrum
p = 2147483647; n = 2147487637; t = p + 1 - n
D = t*t - 4*p
print("factor(D):", gp.eval("factor(%d)" % D))
print("fundamental disc / conductor:")
print(gp.eval("qfbclassno(%d); core = coredisc(%d); core, %d/core" % (D, D, D)))
print("Kronecker (D/3):", gp.eval("kronecker(%d, 3)" % D))
# ramified primes of K
print("factor(|coredisc|):", gp.eval("factor(abs(coredisc(%d)))" % D))
# smallest ramified q and its residue mod n
print(gp.eval("f = factor(abs(coredisc(%d))); q = f[1,1]; q, q %% %d, (-1) %% %d" % (D, n, n)))
