# Y1: smallest non-scalar endomorphism degrees in O_K (NS(E x E) graph classes)
p = 2147483647; n = 2147487637; t = p + 1 - n
# norm form on O_K = Z + Z*w, w = (t + sqrt(D_K))/2... use Z[pi] basis first, then O_K
# element a + b*pi: norm = a^2 + t*a*b + p*b^2 (pi satisfies x^2 - t x + p... careful sign: pi + pibar = t)
# search small b for minimal non-scalar norms
best = []
for b in range(0, 20000):
    # minimize over a near -t*b/2
    a0 = (-t*b) // 2
    for a in range(a0 - 2, a0 + 3):
        N = a*a + t*a*b + p*b*b
        if N > 0 and (a, b) != (0, 0):
            best.append((N, a, b))
best.sort()
print("smallest non-scalar norms in Z[pi]:", best[:8])
target = 2.4e8
near = [x for x in best if abs(x[0] - target)/target < 0.1]
print("near 2.4e8 (reassessment claim):", near[:5])
# also the horizontal-3 refinement: elements (pi - a)/3 with a = root of pi mod 3
print("roots of x^2 - t*x + p mod 3:", gp.eval("polrootsmod(x^2 - (%d)*x + %d, 3)" % (t, p)))
