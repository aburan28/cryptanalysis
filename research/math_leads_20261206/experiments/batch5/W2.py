# W2: classical (2,2)-splitting — 6 branch points, two triples
from sage.all import GF, EllipticCurve, PolynomialRing, HyperellipticCurve
pp = 10007
F = GF(pp)
R = PolynomialRing(F, 'X'); X = R.gen()
# six distinct rational branch points
roots = [F(i) for i in [2, 5, 11, 23, 41, 77]]
h = R(1)
for r in roots:
    h *= (X - r)
print("deg h:", h.degree())
C = HyperellipticCurve(h)
fp = C.frobenius_polynomial()
jac = fp(1)
print("#Jac(C)(F_%d) =" % pp, jac)
f1 = (X - roots[0]) * (X - roots[1]) * (X - roots[2])
f2 = (X - roots[3]) * (X - roots[4]) * (X - roots[5])
# elliptic curves y^2 = f_i : convert to Weierstrass short form via roots
def curve_from_roots(rs):
    # y^2 = (x-a)(x-b)(x-c) = x^3 - s1 x^2 + s2 x - s3
    s1 = sum(rs); s2 = rs[0]*rs[1]+rs[0]*rs[2]+rs[1]*rs[2]; s3 = rs[0]*rs[1]*rs[2]
    # shift x -> x + s1/3 to kill x^2 term
    # y^2 = x^3 + px + q with p = s2 - s1^2/3, q = -s3 - ... compute directly:
    p_ = s2 - s1**2/F(3)
    q_ = -s3 - F(2)*s1**3/F(27) + s1*s2/F(3)
    return EllipticCurve(F, [p_, q_])
E1 = curve_from_roots(roots[:3])
E2 = curve_from_roots(roots[3:])
print("#E1 =", E1.cardinality(), " #E2 =", E2.cardinality(), " product =", E1.cardinality()*E2.cardinality())
print("order identity holds:", jac == E1.cardinality() * E2.cardinality())
# also check the other pairing (123|456 vs 125|4 etc. not needed)
