for p in (19, 31, 59):
    K = GF(p); Rp.<t> = PolynomialRing(K)
    a = [v % p for v in [-28,-17,-12,-5,1,6,9,15,23]]; assert len(set(a)) == 9
    W = HyperellipticCurve(prod(t - v for v in a)).frobenius_polynomial(); F = W.factor()
    print("curve 3, q=%d: %s" % (p, "IRREDUCIBLE (no decomposables)" if len(F) == 1 and F[0][1] == 1 else "REDUCIBLE: %s" % F))
