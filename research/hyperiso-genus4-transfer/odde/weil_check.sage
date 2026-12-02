# Independent curve-level check of the published (3,3)-isogeny of Cosset-Robert Ex. 4.4
# y^2 = x^5 + 82x^4 + 24x^3 + 95x^2 + 16x   -->   y^2 = x^6 + 108   over F_109
p = 109
R.<x> = GF(p)[]
C1 = HyperellipticCurve(x^5 + 82*x^4 + 24*x^3 + 95*x^2 + 16*x)
C2 = HyperellipticCurve(x^6 + 108)
Z1 = C1.zeta_function(); Z2 = C2.zeta_function()
print("p =", p)
print("Z(C1) =", Z1)
print("Z(C2) =", Z2)
print("Weil polynomials equal:", Z1 == Z2)
P = Z1.numerator()
print("Weil polynomial P(T) =", P)
print("#Jac(C1)(F_p) = P(1) =", P(1), " #Jac(C2)(F_p) =", Z2.numerator()(1))
# also over F_{p^2}:  #J(F_{p^2}) = P(1)*P(-1)
print("#Jac(F_{p^2}) = P(1)*P(-1) =", P(1)*P(-1))
