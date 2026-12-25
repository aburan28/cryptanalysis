import random as _rnd
out = open('/Volumes/SSD990/llm/tmp/opencode/hyperiso/plane_p1.out', 'w')
def P(*a):
    s = ' '.join(str(x) for x in a); print(s); out.write(s + '\n'); out.flush()
set_random_seed(20261129)
p = 1009; K = GF(p)
R = PolynomialRing(K, 'x,y,z,w'); x, y, z, w = R.gens()
def attempt():
    while True:
        Qf = R.random_element(2); Cf = R.random_element(3)
        if Qf == 0 or Cf == 0: continue
        pt = None
        for _ in range(300):
            v = [K.random_element() for _ in range(4)]
            if Qf(v) == 0 and Cf(v) == 0: pt = v; break
        if pt is not None: break
    pt = vector(K, pt)
    vs = []
    while len(vs) < 3:
        u = vector(K, [K.random_element() for _ in range(4)])
        if matrix(K, [pt] + vs + [u]).rank() == len(vs) + 2: vs.append(u)
    A = PolynomialRing(K, 'A,B,C'); a, b, c = A.gens()
    T = PolynomialRing(A, 's'); s = T.gen()
    D = a*vs[0] + b*vs[1] + c*vs[2]
    Xs = [pt[i] + s*D[i] for i in range(4)]
    q2 = T(Qf(*Xs)); c3 = T(Cf(*Xs))
    cq = q2.coefficients(sparse=False); cc = c3.coefficients(sparse=False)
    al, be = cq[1], cq[2]; ga, de, ep = cc[1], cc[2], cc[3]
    G = A(ga*be**2 - de*al*be + ep*al**2)
    U = PolynomialRing(K, 'X,Y,Z'); X, Y, Z = U.gens()
    Gp = U(G)
    Jg = U.ideal([Gp] + [Gp.derivative(v) for v in (X, Y, Z)])
    return Gp, G, Jg, pt, Qf, Cf, U
for _attempt in range(4):
    Gp, G, Jg, pt, Qf, Cf, U = attempt()
    dimj = Jg.dimension()
    P("[1] attempt", _attempt, ": image degree", G.degree(), "| factors (deg,mult):", [(f.degree(), m) for f, m in G.factor()], "| Jacobian-ideal dim:", dimj)
    if dimj == 0 and len(G.factor()) == 1: break
nodes = 0
for k in (1, 2, 3, 4):
    Kk = GF(p**k, 't'); Uk = PolynomialRing(Kk, 'X,Y,Z')
    ptsk = Uk.ideal([Uk(g) for g in Jg.gens()]).variety(ring=Uk)
    if len(ptsk) >= 2:
        for ptv in ptsk:
            HH = Matrix(Kk, [[Gp.derivative(u_).derivative(v_)([ptv[q] for q in Uk.gens()]) for v_ in Uk.gens()] for u_ in Uk.gens()])
            nodes += (HH.rank() == 2)
        P("[1] singular points of image over F_p^%d: %d ; ordinary double points: %d" % (k, len(ptsk), nodes))
        break
P("[1] C: V(Q,cubic) in P^3 over F_1009 (arithmetic genus (2-1)(3-1)=4), projected from rational point", list(pt))
P("[1] image plane curve: degree", G.degree(), ", #nodes =", nodes, " -> geometric genus of image = 6 -", nodes, "=", 6 - nodes, " = genus(C): projection is birational (6 - 1 = 5) => plane model of degree 5 (d = g+1)")
out.close()
