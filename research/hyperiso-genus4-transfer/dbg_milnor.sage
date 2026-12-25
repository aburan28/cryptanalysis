q = 3; K = GF(q)
R = PolynomialRing(K, 'x,y,z,t'); X, Y, Z, W = R.gens()
Qp = X*Y + W^2
Cp = -Y^3 + Y^2*Z + X*Z^2 - Z^3 + X^2*W - Y^2*W - Y*Z*W
# smoothness check of C = V(Q,C)
Jm = Matrix(R, 2, 4, [Qp.derivative(v) for v in R.gens()] + [Cp.derivative(v) for v in R.gens()])
mins = [m for m in Jm.minors(2) if m != 0]
Ising = R.ideal([Qp, Cp] + [m for m in mins if m != 0])
print("singular-locus ideal dimension (affine cone; 1 = finite projective set):", Ising.dimension())
pt = None
for a in K:
    for b in K:
        for c in K:
            for d in K:
                if (a,b,c,d) != (0,0,0,0) and Qp(a,b,c,d) == 0 and Cp(a,b,c,d) == 0: pt = vector(K,(a,b,c,d)); break
            if pt: break
        if pt: break
    if pt: break
print("pt =", list(pt))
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
U = PolynomialRing(K, 'X,Y,Z'); XU, YU, ZU = U.gens(); Gp = U(G)
print("deg G:", Gp.degree(), "| Q(pt+sD) = s*(al*s+be) with al, be:", al.degree(), be.degree())
# is the ruling line through pt tangent to C at pt?  direction of ruling = vertex - pt ; vertex = (0,0,1,0)
ver = vector(K, (0,0,1,0)); dR = ver - pt
gradC = vector(K, [Cp.derivative(v)(*pt) for v in R.gens()]); gradQ = vector(K, [Qp.derivative(v)(*pt) for v in R.gens()])
# tangent direction = kernel of the 2x4 Jacobian at pt
Mj = Matrix(K, [list(gradQ), list(gradC)])
tandir = Mj.right_kernel().basis()[0]
print("tangent direction at pt:", list(tandir), "| ruling direction:", list(dR), "| proportional:", Matrix(K,[list(tandir), list(dR)]).rank() == 1)
# singular points of G and Milnor numbers via normal bases in every chart
sing = []
for kk in (1, 2):
    Fk = GF(q**kk, 'v'); Uk = PolynomialRing(Fk, 'X,Y,Z'); Gk = Uk(Gp)
    for (i0, j0, k0) in ((0,1,2),(1,0,2),(2,0,1)):
        Bk = PolynomialRing(Fk, 'r,t'); rk, tk = Bk.gens()
        g = Bk(Gk.subs({k0: 1, i0: rk, j0: tk}))
        Jg = Bk.ideal([g.derivative(rk), g.derivative(tk)])
        if Jg.dimension() != 0: print("chart", k0, "dim", Jg.dimension()); continue
        for p_ in Jg.variety():
            v = [Fk(0),Fk(0),Fk(0)]; v[k0] = Fk(1); v[i0] = p_[rk]; v[j0] = p_[tk]
            key = None
            for idx in range(3):
                if v[idx] != 0: key = tuple(x / v[idx] for x in v); break
            if key in sing: continue
            sing.append(key)
print("singular points:", [tuple(x) for x in sing])
for key in []:
    k0 = next(i for i in range(3) if key[i] == 1); i0, j0 = [i for i in range(3) if i != k0]
    Bk = PolynomialRing(Fk, 'r,t'); rk, tk = Bk.gens()
    g = Bk(Uk(Gp).subs({k0: 1, i0: rk, j0: tk}))
    Jg = Bk.ideal([g.derivative(rk), g.derivative(tk)])
    loc = Bk.ideal(Jg.gens() + [(rk - key[i0])**8, (tk - key[j0])**8])
    print("  point", tuple(x), "local Jacobian algebra dim:", len(loc.normal_basis()), "| multiplicity of G at point:", g.subs({rk: rk + key[i0], tk: tk + key[j0]}).degree() , "| lowest degree term:", g.subs({rk: rk + key[i0], tk: tk + key[j0]}).polynomial(tk).list()[0] if True else None)
# point counts of G vs C over F_3, F_9, F_27
def countG(Kk):
    Uk = PolynomialRing(Kk, 'X,Y,Z'); g = Uk(Gp); n = 0
    for x in Kk:
        for y in Kk:
            if g(x, y, Kk(1)) == 0: n += 1
    for x in Kk:
        if g(x, Kk(1), Kk(0)) == 0: n += 1
    if g(Kk(1), Kk(0), Kk(0)) == 0: n += 1
    return n
for i in (1, 2, 3):
    print("#G(F_3^%d) = %d   (#C was %s)" % (i, countG(GF(q**i, 'a')), [4, 10, 25][i-1]))
print("---- fibres of the projection C -> G")
Mt = matrix(K, [pt] + vs).inverse()
print('basis matrix invertible:', Mt.ncols() == 4)
for i in (1, 2, 3):
    Kk = GF(q**i, 'a'); Rk = PolynomialRing(Kk, 'x,y,z,t'); Qk = Rk(Qp); Ck = Rk(Cp); Uk = PolynomialRing(Kk, 'X,Y,Z'); Gk = Uk(Gp)
    ptk = vector(Kk, [Kk(v) for v in pt])
    fib = {}; seen = set()
    nC = 0
    for a in Kk:
        for b in Kk:
            for c in Kk:
                for d in Kk:
                    if (a, b, c, d) != (0, 0, 0, 0) and Qk(a, b, c, d) == 0 and Ck(a, b, c, d) == 0:
                        nC += 1
                        Qv = vector(Kk, (a, b, c, d))
                        for idx in range(4):
                            if Qv[idx] != 0: Qv = Qv / Qv[idx]; break
                        if Qv in seen: continue
                        seen.add(Qv)
                        if Qv == ptk or Qv == -ptk: continue
                        Dq = Qv - ptk
                        co = vector(Kk, [Kk(x) for x in (vector(Kk, [Kk(t_) for t_ in Qv]) * Mt.change_ring(Kk))])[1:]
                        key = None
                        for idx in range(3):
                            if co[idx] != 0: key = tuple(x / co[idx] for x in co); break
                        fib[key] = fib.get(key, 0) + 1
    imgs = sorted(fib.items(), key=lambda kv: -kv[1])
    print("F_3^%d: #C = %d, #image points = %d, fibre sizes histogram = %s" % (i, nC, len(fib), sorted([v for k, v in fib.items()], reverse=True)))
    for k_, v_ in imgs[:3]:
        singp = Gk.derivative(Uk.gen(0))(*k_) == 0 and Gk.derivative(Uk.gen(1))(*k_) == 0 and Gk.derivative(Uk.gen(2))(*k_) == 0
        print("    image point", tuple(x for x in k_), "fibre", v_, "on G:", Gk(*k_) == 0, "singular:", singp)
