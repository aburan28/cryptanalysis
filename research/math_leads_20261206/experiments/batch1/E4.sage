# E4: embedding spectrum
p = 2147483647; n = 2147487637; t = p + 1 - n
D = t*t - 4*p
print("factor(D):", gp.eval("factor(%d)" % D))
print("coredisc:", gp.eval("coredisc(%d)" % D))
print("conductor:", D // int(gp.eval("coredisc(%d)" % D)))
print("Kronecker (D/3):", gp.eval("kronecker(%d, 3)" % D))
print("factor |coredisc|:", gp.eval("factor(abs(coredisc(%d)))" % D))
print("smallest ramified prime q:", gp.eval("f = factor(abs(coredisc(%d))); f[1,1]" % D))
q = 3
print("q=3 residue mod n: 3 =", 3, "; n-3 =", n-3)
print("note: q=3 is ramified (3^2 | D); (D/3)=0")
