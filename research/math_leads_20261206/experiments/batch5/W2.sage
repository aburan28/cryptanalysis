# W2 fixed: (2,2)-gluing order identity on a small analogue
pp = 10007
F = GF(pp)
R = PolynomialRing(F, 'X'); X = R.gen()
def full2(a, b):
    f = X^3 + F(a)*X + F(b)
    rs = f.roots(multiplicities=False)
    return (f, rs) if len(rs) == 3 else None
found1 = None
for a in range(-5, 6):
    for b in range(1, 40):
        r = full2(a, b)
        if r and EllipticCurve(F, [a, b]).discinant() != 0 if False else r:
            try:
                E1 = EllipticCurve(F, [a, b])
                if E1.discriminant() != 0:
                    f1, rs1 = r
                    found1 = (E1, f1, rs1)
                    break
            except Exception: pass
    if found1: break
E1, f1, rs1 = found1
print("E1:", E1, "#E1 =", E1.cardinality())
found2 = None
for a in range(-5, 6):
    for b in range(1, 40):
        try:
            E2 = EllipticCurve(F, [a, b])
        except Exception: continue
        if E2.discriminant() == 0: continue
        f2 = X^3 + F(a)*X + F(b)
        rs2 = f2.roots(multiplicities=False)
        if len(rs2) == 3 and len(set(rs2) & set(rs1)) >= 2:
            found2 = (E2, f2); break
    if found2: break
E2, f2 = found2
print("E2:", E2, "#E2 =", E2.cardinality())
h = (f1 * f2).squarefree_part()
print("squarefree deg h:", h.degree())
C = HyperellipticCurve(h)
try:
    fp = C.frobenius_polynomial()
    jac = fp(1)
    print("#Jac(C)(F_%d) =" % pp, jac)
    print("#E1*#E2 =", E1.cardinality() * E2.cardinality())
    print("order identity holds:", jac == E1.cardinality() * E2.cardinality())
except Exception as e:
    print("frobenius_polynomial failed:", e)
