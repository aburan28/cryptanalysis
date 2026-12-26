for p in (31, 59, 47, 41):
    K = GF(p); R = PolynomialRing(K, 't'); t = R.gen(); a = [-40,-25,-19,-8,4,11,18,27,36]
    if len(set(K(v) for v in a)) < 9: print("c4 p=%d collision" % p); continue
    W = HyperellipticCurve(prod([t - K(v) for v in a])).frobenius_polynomial(); F = W.factor()
    print("c4 q=%d: %s" % (p, "IRREDUCIBLE" if len(F) == 1 and F[0][1] == 1 else "REDUCIBLE %s" % F))
