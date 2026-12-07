# X2: count F_p-roots of Phi_3(j(E), X): End(E) = O_K vs Z[pi]
p = 2147483647
F = GF(p)
jE = 1390704497
gp.eval("ph = polmodular(3)")   # classical modular poly level 3, vars x,y
gp.eval("q = subst(ph, x, %d)" % jE)
print("degree of Phi_3(jE, X):", gp.eval("poldegree(q)"))
print("roots mod p:", gp.eval("r = polrootsmod(q, %d); #r" % p))
print("(4 roots => End(E) contains O_K-class order; 1-2 => Z[pi] only)")
