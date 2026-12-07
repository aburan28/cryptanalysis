# W2: (2,2)-gluing order identity on a small analogue
pp = 10007
F = GF(pp)
# two curves with full rational 2-torsion
import itertools
def find_full_2torsion():
    for a in range(-5, 6):
        for b in range(1, 40):
            try:
                E = EllipticCurve(F, [a, b])
            except Exception:
                continue
            if E.discriminant() == 0: continue
            x2 = (x^3 + a*x + b)
            roots = x2.roots(multiplicities=False)
            if len(roots) == 3:
                return E
    return None
R = F['x']; x = R.gen()
E1 = find_full_2torsion()
print("E1:", E1, "#E1 =", E1.cardinality())
f1 = x^3 + E1.a4()*x + E1.a6()
# second curve sharing two 2-torsion x-values -> gluing
roots1 = f1.roots(multiplicities=False)
E2 = None
for a in range(-5, 6):
    for b in range(1, 40):
        f2 = x^3 + a*x + b
        rs = f2.roots(multiplicities=False)
        if len(rs) == 3 and len(set(rs) & set(roots1)) >= 2:
            try:
                E2 = EllipticCurve(F, [a, b])
                if E2.discriminant() != 0: break
            except Exception: pass
    if E2 is not None: break
print("E2:", E2, "#E2 =", E2.cardinality())
f2 = x^3 + E2.a4()*x + E2.a6()
# genus-2 curve C: y^2 = f1 * f2 (if squarefree product)
h = f1 * f2
print("deg h:", h.degree())
# make squarefree by removing repeated factors
h = h.squarefree_part() if h.gcd(h.derivative()).degree() > 0 else h
print("squarefree deg:", h.degree())
C = HyperellipticCurve(h)
N1 = C.cardinality(extension_degree=1)
N2 = C.cardinality(extension_degree=2)
# Jac order from zeta: #Jac = ... use Sage: C.frobenius_polynomial() if available
try:
    fp = C.frobenius_polynomial()
    jac = fp(1)
    print("#Jac(C)(F_%d) =" % pp, jac)
    print("#E1*#E2 =", E1.cardinality() * E2.cardinality())
    print("identity holds:", jac == E1.cardinality() * E2.cardinality())
except Exception as e:
    print("frobenius_polynomial failed:", e)
    print("point counts:", N1, N2)
