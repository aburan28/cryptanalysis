q = 3; K = GF(q)
R = PolynomialRing(K, 'x,y,z,t'); X, Y, Z, W = R.gens()
Qp = X*Y + W^2
Cp = -Y^3 + Y^2*Z + X*Z^2 - Z^3 + X^2*W - Y^2*W - Y*Z*W
pt = vector(K, (1,0,0,0))
set_random_seed(1)
vs = []
while len(vs) < 3:
    u = vector(K, [K.random_element() for _ in range(4)])
    if matrix(K, [pt] + vs + [u]).rank() == len(vs) + 2: vs.append(u)
A = PolynomialRing(K, 'A,B,C'); a_, b_, c_ = A.gens()
T = PolynomialRing(A, 's'); s = T.gen()
D = a_*vs[0] + b_*vs[1] + c_*vs[2]
Xs = [pt[i] + s*D[i] for i in range(4)]
q2 = T(Qp(*Xs)); c3 = T(Cp(*Xs))
cq = q2.coefficients(sparse=False); cc = c3.coefficients(sparse=False)
al, be = cq[1], cq[2]; ga, de, ep = cc[1], cc[2], cc[3]
G = A(ga*be**2 - de*al*be + ep*al**2)
print("G =", G)
U = PolynomialRing(K, 'X,Y,Z'); Gp = U(G)
K9 = GF(81, 'v'); U9 = PolynomialRing(K9, 'X,Y,Z'); G9 = U9(Gp)
for p in [(0,1,0),(0,1,1),(0,1,2),(1,2,1),(1,1,2),(1,0,0)]:
    grad = [G9.derivative(v)(*p) for v in U9.gens()]
    print(p, "G =", G9(*p), "| grad =", grad)
# find ALL geometric singular points properly: projective variety over GF(81) in each chart
sing = set()
for (i0, j0, k0) in ((0,1,2),(1,0,2),(2,0,1)):
    B = PolynomialRing(K9, 'r,t'); rk, tk = B.gens()
    g = B(G9.subs({U9.gen(k0): K9(1), U9.gen(i0): rk, U9.gen(j0): tk}))
    Jg = B.ideal([g] + [g.derivative(v) for v in B.gens()])
    for p in Jg.variety():
        v = [K9(0),K9(0),K9(0)]; v[k0] = K9(1); v[i0] = p[rk]; v[j0] = p[tk]
        idx = next(i for i in range(3) if v[i] != 0)
        sing.add(tuple(x / v[idx] for x in v))
print("geometric singular points over F_81:", sorted(sing))
for key in sing:
    k0 = next(i for i in range(3) if key[i] == 1); i0, j0 = [i for i in range(3) if i != k0]
    B = PolynomialRing(K9, 'r,t'); rk, tk = B.gens()
    g = B(G9.subs({U9.gen(k0): K9(1), U9.gen(i0): rk, U9.gen(j0): tk}))
    Jg = B.ideal([g.derivative(rk), g.derivative(tk)])
    loc = B.ideal(Jg.gens() + [(rk - key[i0])**8, (tk - key[j0])**8])
    print("  ", tuple(x.polynomial() if hasattr(x,'polynomial') else x for x in key), "Milnor number:", len(loc.normal_basis()))
