C = {"c1": [-13,-9,-4,-1,2,5,11,14,20], "c2": [-31,-22,-17,-6,3,8,15,26,33], "c3": [-28,-17,-12,-5,1,6,9,15,23]}
for p in (7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59):
    K = GF(p); R = PolynomialRing(K, 't'); t = R.gen(); W = {}
    if any(len(set(K(v) for v in a)) < 9 for a in C.values()): print("p=%d collision" % p); continue
    for k, a in C.items():
        H = HyperellipticCurve(prod([t - K(v) for v in a])); W[k] = H.frobenius_polynomial()
    print("p=%d  c2==c3: %s   c1==c2: %s   c1==c3: %s" % (p, W["c2"] == W["c3"], W["c1"] == W["c2"], W["c1"] == W["c3"]))
