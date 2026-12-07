# X7: summation-geometry surrogate at p' = 10007
pp = 10007
F = GF(pp)
try:
    E = EllipticCurve(F, [-3, 21])
    disc_ok = E.discriminant() != 0
    N = E.cardinality()
    t = pp + 1 - N
    print("discriminant nonzero:", disc_ok)
    print("a_p' =", t, " ordinary?", t % pp != 0)
    print("#E =", N, " factor:", factor(N))
    # pair-sum coverage on the surrogate: x-set of B' points, B' = 24
    pts = [P for P in E.points() if P[0] != 0][:400]
    xs = [int(P[0]) for P in pts]
    B2 = 24
    base = xs[:B2]
    sums = set()
    for a in base:
        for b in base:
            sums.add((a+b) % pp)
    print("B'=%d pair-sum distinct sums: %d / %d = %.3f" % (B2, len(sums), pp, float(len(sums))/pp))
    print("random baseline: %.3f" % (1 - (1-1.0/pp)^(B2*(B2+1)/2)))
except Exception as e:
    print("surrogate failed:", e)
