# X1: E[2](F_p) structure: is x^3-3x+21 irreducible mod p?
p = 2147483647
print("factormod:", gp.eval("factormod(x^3 - 3*x + 21, %d)" % p))
print("=> E[2](F_p) trivial iff irreducible (no rational 2-torsion)")
