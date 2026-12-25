# E3: Cl(Z[pi]) structure, exponent vs n-1
p = 2147483647; n = 2147487637; t = p + 1 - n
D = t*t - 4*p
q = gp.eval("quadclassunit(%d)" % D)
print("quadclassunit(D):", q)
print("n-1 factor:", gp.eval("factor(%d)" % (n-1)))
