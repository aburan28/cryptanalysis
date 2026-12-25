# Y1b: the O_K lattice (conductor 3) — the reassessment's graph-of-omega class
p = 2147483647; n = 2147487637; t = p + 1 - n
D = t*t - 4*p
D_K = D // 9
print("D_K =", D_K, " (1-D_K)/4 =", (1 - D_K)//4)
# O_K = Z + Z*w, w = (1 + sqrt(D_K))/2; norm(a + b*w) = a^2 + a*b + b^2*(1-D_K)/4
best = []
c1 = (1 - D_K) // 4
for b in range(0, 5000):
    for a in range(-b//2 - 2, -b//2 + 3):
        N = a*a + a*b + b*b*c1
        if N > 0 and (a, b) != (0, 0) and (a, b) != (1, 0) and (a, b) != (-1, 0):
            best.append((N, a, b))
best.sort()
print("smallest non-scalar norms in O_K:", best[:8])
print("b=1, a=0 norm:", c1, " (~2.4e8 claim:", abs(c1 - 2.4e8)/2.4e8 < 0.02, ")")
