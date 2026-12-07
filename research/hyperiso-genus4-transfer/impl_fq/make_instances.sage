# Generate genus-4 hyperelliptic curves over F_11 (and F_19) with 9 rational branch points;
# record branch points, point counts (verification data), and simple-factor test.
q = 11; K = GF(q)
R.<x> = PolynomialRing(K)
import json, itertools, random
random.seed(int(4))
inst = []
pts = list(range(11))
for trial in range(8):
    a = random.sample(pts, 9)
    f = prod(x - t for t in a)
    H = HyperellipticCurve(f)
    counts = [int(c) for c in H.count_points(4)]
    wp = H.frobenius_polynomial()
    inst.append({"a": a, "counts": counts, "weil": str(wp) if wp else None})
    print("a=%s  #H(F_11^i)=%s  Weil=%s" % (a, counts, wp))
json.dump(inst, open("instances_11.json","w"), indent=1)
q = 19; K = GF(q); random.seed(int(5))
inst2 = []
for trial in range(4):
    a = random.sample(range(19), 9)
    f = prod(x - t for t in a)
    H = HyperellipticCurve(f)
    counts = [int(c) for c in H.count_points(2)]
    inst2.append({"a": a, "counts": counts})
    print("q=19 a=%s counts=%s" % (a, counts))
json.dump(inst2, open("instances_19.json","w"), indent=1)
