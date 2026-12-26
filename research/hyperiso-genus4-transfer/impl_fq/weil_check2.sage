R.<x> = ZZ[]
for p in (31, 59):
    K = GF(p); Rp.<t> = PolynomialRing(K)
    a = [v % p for v in [-31,-22,-17,-6,3,8,15,26,33]]
    assert len(set(a)) == 9, (p, a)
    H = HyperellipticCurve(prod(t - v for v in a)); W = H.frobenius_polynomial(); F = W.factor()
    print("curve 2, q=%d: %s -> %s" % (p, W, "IRREDUCIBLE" if len(F) == 1 and F[0][1] == 1 else "REDUCIBLE: %s" % F))
