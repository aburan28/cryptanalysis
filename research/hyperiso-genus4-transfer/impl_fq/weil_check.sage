R.<x> = ZZ[]
for p in (19, 31, 59):
    K = GF(p); Rp.<t> = PolynomialRing(K)
    a = [v % p for v in [-13,-9,-4,-1,2,5,11,14,20]]
    assert len(set(a)) == 9, p
    H = HyperellipticCurve(prod(t - v for v in a))
    W = H.frobenius_polynomial()
    F = W.factor()
    print("q=%d: Weil polynomial %s" % (p, W))
    print("      factorization over ZZ: %s  -> %s" % (F, "IRREDUCIBLE (no decomposable ppav in the class)" if len(F) == 1 and F[0][1] == 1 else "REDUCIBLE"))
