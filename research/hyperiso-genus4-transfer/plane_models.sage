# Plane-model degrees and Diem's line-splitting heuristic (genus 4).
# sage plane_models.sage   ->  plane_models.out
import time, random as _rnd
out = open('/Volumes/SSD990/llm/tmp/opencode/hyperiso/plane_models.out', 'w')
def P(*a):
    s = ' '.join(str(x) for x in a); print(s); out.write(s + '\n'); out.flush()
set_random_seed(20261129)

# ---------- 1. Non-hyperelliptic genus 4: (2,3)-intersection in P^3, project from a rational point ----------
p = 1009
K = GF(p)
R = PolynomialRing(K, 'x,y,z,w'); x, y, z, w = R.gens()
while True:
    Qf = R.random_element(2); Cf = R.random_element(3)
    if Qf == 0 or Cf == 0: continue
    pt = None
    for _ in range(300):
        v = [K.random_element() for _ in range(4)]
        if Qf(v) == 0 and Cf(v) == 0: pt = v; break
    if pt is not None: break
pt = vector(K, pt)
P("[1] C = V(quad,cubic) in P^3 over F_%d; base point %s" % (p, list(pt)))
vs = []
while len(vs) < 3:
    u = vector(K, [K.random_element() for _ in range(4)])
    if matrix(K, [pt] + vs + [u]).rank() == len(vs) + 2: vs.append(u)
A = PolynomialRing(K, 'A,B,C'); a, b, c = A.gens()
T = PolynomialRing(A, 's'); s = T.gen()
D = a*vs[0] + b*vs[1] + c*vs[2]
Xs = [pt[i] + s*D[i] for i in range(4)]
q2 = T(Qf(*Xs)); c3 = T(Cf(*Xs))
P("[1] checks: Q(pt)=%d C(pt)=%d ; deg_s Q=%d deg_s C=%d" % (Qf(*pt), Cf(*pt), q2.degree(), c3.degree()))
cq = q2.coefficients(sparse=False); cc = c3.coefficients(sparse=False)
al, be = cq[1], cq[2]
ga, de, ep = cc[1], cc[2], cc[3]
G = A(ga*be**2 - de*al*be + ep*al**2)
P("[1] image plane curve G = Res_s(al*s+be, ga*s^2+de*s+ep): total degree", G.degree(), "(expect 5 = 6-1)")
U = PolynomialRing(K, 'X,Y,Z'); X, Y, Z = U.gens()
Gp = U(G); Cpl = Curve(Gp)
P("[1] G irreducible?", Gp.factor().__len__() == 1)
Jg = U.ideal([Gp] + [Gp.derivative(v) for v in (X, Y, Z)])
P("[1] Jacobian ideal dimension (expect 0):", Jg.dimension())
nodes = None
for k in (1, 2, 3, 4):
    Kk = GF(p**k, 't'); Uk = PolynomialRing(Kk, 'X,Y,Z')
    ptsk = Uk.ideal([Uk(g) for g in Jg.gens()]).variety(ring=Uk)
    if len(ptsk) >= 2:
        nn = 0
        for ptv in ptsk:
            HH = Matrix(Kk, [[Gp.derivative(u_).derivative(v_)([ptv[q] for q in Uk.gens()]) for v_ in Uk.gens()] for u_ in Uk.gens()])
            nn += (HH.rank() == 2)
        nodes = nn
        P("[1] singular points over F_p^%d: %d ; ordinary double points among them: %d" % (k, len(ptsk), nn))
        break
P("[1] geometric genus of image = (5-1)(5-2)/2 - #nodes = %d  == genus(C) = 4 => the projection is birational (degree 6 - 1 = 5)." % (6 - nodes))

# ---------- 2. Hyperelliptic genus 4: RR spaces on the degree-9 plane model ----------
K = GF(1009)
Fz = PolynomialRing(K, 'X'); X = Fz.gen()
while True:
    f9 = Fz.random_element(9)
    if f9.degree() == 9 and f9.is_squarefree(): break
Fp3 = PolynomialRing(K, 'u,v,t'); u, v, t = Fp3.gens()
model = v**2*t**7 - sum(f9[i]*u**i*t**(8 - i) for i in range(10))
Hpl = Curve(model)
P("[2] H: y^2 = f(x), deg f = 9; plane model degree", Hpl.defining_polynomial().degree(), " geometric genus (Sage):", Hpl.genus())
def pt_on_curve():
    while True:
        x0 = K.random_element()
        if f9(x0) == 0 or not f9(x0).is_square(): continue
        y0 = f9(x0).sqrt()
        return Hpl(x0, y0, 1), Hpl(x0, -y0, 1)
def involves_y(g): return any(m[1] != 0 for m in g.exponents())
# (a) six points with distinct x-coordinates
pts = []; xs = set()
while len(pts) < 6:
    Q1, Q2 = pt_on_curve()
    if Q1[0] in xs: continue
    xs.add(Q1[0]); pts.append(Q1)
D6 = sum(Hpl.divisor([q]) for q in pts)
rr6 = D6.riemann_roch_basis()
P("[2] (a) dim L(P1+...+P6) =", len(rr6), "(expect 3); basis functions NOT rational in x alone:", sum(1 for g in rr6 if involves_y(g)), "of", len(rr6),
  " -> g^2_6 not composed with the hyperelliptic involution => birational plane sextic (d = 6)")
# (b) 2F + iota(P3) = F1 + F2 + iota(P3)  ~  K - P3  (since K ~ F1+F2+F3 and F3 = P3 + iota(P3))
P1, P1i = pt_on_curve(); P2, P2i = pt_on_curve(); P3, P3i = pt_on_curve()
D5 = Hpl.divisor([P1]) + Hpl.divisor([P1i]) + Hpl.divisor([P2]) + Hpl.divisor([P2i]) + Hpl.divisor([P3i])
rr5 = D5.riemann_roch_basis()
P("[2] (b) dim L(2F + iota(P3)) =", len(rr5), "(expect 3); basis functions involving y:", sum(1 for g in rr5 if involves_y(g)),
  " -> L(K-P) = L(2F) = <1,x,x^2> : the map is composed (image = conic), so no plane quintic model via |K-P|")

# ---------- 3. Diem's line-splitting heuristic on the plane quintic y^3 = f5(x) (cyclic trigonal genus 4) ----------
p3 = 10039  # p-1 = 2*3*7*239
G3 = GF(p3); Fx = PolynomialRing(G3, 'x'); x = Fx.gen()
while True:
    f5 = Fx.random_element(5)
    if f5.degree() == 5 and f5.is_squarefree(): break
e3 = (p3 - 1) // 3
cubes_x = [x0 for x0 in G3 if x0 != 0 and f5(x0) != 0 and f5(x0)**e3 == 1]
P("[3] y^3=f5(x) over F_%d: #x with f(x) a nonzero cube = %d (p/3 = %.0f)" % (p3, len(cubes_x), p3 / 3))
def run(Ssize, trials):
    S = set(_rnd.sample(cubes_x, Ssize))
    pts = []
    for x0 in S:
        for y0 in f5(x0).nth_root(3, all=True): pts.append((x0, y0))
    hits = 0; used = 0
    for _ in range(trials):
        (x1, y1), (x2, y2) = _rnd.choice(pts), _rnd.choice(pts)
        if x1 == x2: continue
        m = (y2 - y1) / (x2 - x1); cc = y1 - m * x1
        q, r = ((m*x + cc)**3 - f5).quo_rem((x - x1)*(x - x2))
        if r != 0: continue
        roots = q.roots(multiplicities=False)
        used += 1
        if len(roots) == 3 and all(xr in S for xr in roots): hits += 1
    return len(pts), used, hits
for Ssize in (p3 // 5, p3 // 3):
    trials = 20000
    nfb, used, hits = run(Ssize, trials)
    pred = (Ssize / p3)**3 / 6.0
    P("[3] |S|=%d |FB|=%d trials=%d fully-FB lines=%d empirical=%.5f heuristic=%.5f ratio=%.2f"
      % (Ssize, nfb, used, hits, hits / used, pred, (hits / used) / pred))
P("[3] threshold N >= 6^(1/4) p^(3/4) = %.0f for N relations from N^2 lines (r=(d-2)/(d-1)=3/4 -> exponent 4/3)"
  % (float(6)**0.25 * float(p3)**0.75))
out.close()
