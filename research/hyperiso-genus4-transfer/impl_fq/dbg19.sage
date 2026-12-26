q = 19; K = GF(19); R.<x> = PolynomialRing(K)
import random
random.seed(int(5))
for trial in range(6):
    a = random.sample(range(19), 9)
    f = prod(x - t for t in a)
    print(trial, "a=", a, " squarefree:", f.gcd(f.derivative()) == 1, " deg:", f.degree())
    try:
        H = HyperellipticCurve(f)
        print("   ok, #H(F19) =", H.count_points(1))
    except Exception as e:
        print("   FAIL:", e)
        print("   f =", f)
