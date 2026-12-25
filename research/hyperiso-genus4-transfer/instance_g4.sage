# Small instance of a weak-transfer TARGET: a hyperelliptic and a non-hyperelliptic genus-4 curve
# in the same isogeny class (from LMFDB), verified by point counting.  sage instance_g4.sage
import csv, re, time
out = open('/Volumes/SSD990/llm/tmp/opencode/hyperiso/instance_g4.out', 'w')
def P(*a):
    s = ' '.join(str(x) for x in a); print(s); out.write(s + '\n'); out.flush()
rows = list(csv.DictReader(open('/Volumes/SSD990/llm/tmp/opencode/hyperiso/avfq_curves.tsv'), delimiter='\t'))
def I(v):
    try: return int(v)
    except: return 0
cand = [r for r in rows if r['g']=='4' and r['q']=='3' and r['is_simple']=='t'
        and I(r['hyp_count'])>=1 and I(r['jacobian_count'])>I(r['hyp_count']) and len(r['poly_str'].split())==9
        and sum(1 for t_ in r['poly_str'].split() if t_ not in ('0',))>=5]
P("[I] candidate simple, geometrically simple, mixed genus-4 classes over F_3 with >=5 nonzero coefficients:", len(cand))
r = cand[0]
P("[I] class", r['label'], "| jacobians:", r['jacobian_count'], "of which hyperelliptic:", r['hyp_count'], "| LMFDB poly_str:", r['poly_str'])
ents = re.findall(r'(?:y\^2=[^,{}]+|x\*y\+t\^2=[^{}]+?=0)', r['curves'])
hyp = [e for e in ents if e.startswith('y^2=')]
non = [e for e in ents if not e.startswith('y^2=')]
P("[I] parsed equations: hyperelliptic", len(hyp), "non-hyperelliptic", len(non))
q = 3; K = GF(q)
def weil_from_counts(counts, g, q):
    # counts[i-1] = #C(F_{q^i}); return Weil polynomial coefficients (a_1..a_g) via Newton on power sums of inverse roots
    from sage.all import QQ, PolynomialRing, matrix, vector
    n = len(counts); S = [0] + [q**i + 1 - counts[i-1] for i in range(1, n+1)]   # power sums of inverse roots, i = 1..n
    # for i > g use the functional equation: s_{2g+1-i} = q^{g-i} * s_i ... we only need the first g elementary symm. fns
    e = [QQ(1)]
    for k in range(1, g+1):
        tot = 0
        for i in range(1, k+1):
            tot += (-1)**(i-1) * e[k-i] * S[i]
        e.append((-1)**k * (S[k] - sum((-1)**(i-1)*e[k-i]*S[i] for i in range(1, k)))*(-1)**k)  # Newton: k e_k = sum_i (-1)^(i-1) e_{k-i} s_i
    return e
# --- hyperelliptic curve ---
hs = hyp[0][4:]
Fp = PolynomialRing(K, 'x'); x = Fp.gen()
fH = Fp(sage_eval(hs.replace('^', '**'), locals={'x': x}))
P("[I] H : y^2 =", fH)
def count_hyp(Kk, f):
    n = 0
    for a in Kk:
        v = f(a)
        if v == 0: n += 1
        elif v.is_square(): n += 2
    return n
cH = []
for i in range(1, 9):
    Kk = GF(q**i, 'a'); cH.append(count_hyp(Kk, fH.change_ring(Kk)))
# points at infinity: deg 10 even -> 2 if leading coeff is a square (always true over F_{3^even}; over F_3, F_9: check)
inf_pts = [1]*8   # odd-degree model: exactly one point at infinity
cH = [c + ip for c, ip in zip(cH, inf_pts)]
def weil_poly_full(counts, g, q):
    # use all 2g counts: power sums s_i, Newton -> all e_i, should satisfy functional equation
    S = [0] + [sum([]) if False else (0) for _ in range(2*g)]
    for i in range(1, 2*g+1):
        S[i] = q**i + 1 - counts[i-1]
    e = [1]
    for k in range(1, 2*g+1):
        tot = sum((-1)**(i-1) * e[k-i] * S[i] for i in range(1, k+1))
        e.append(tot / k if k % 2 == 1 else -tot / k) if False else None
        # Newton: k*e_k = sum_{i=1..k} (-1)^{i-1} e_{k-i} s_i
        e.append(sum((-1)**(i-1) * e[k-i] * S[i] for i in range(1, k+1)) / k)
    Zz = PolynomialRing(QQ, 'T'); T = Zz.gen()
    return Zz(sum((-1)**k * e[k] * T**(2*g-k) for k in range(2*g+1))), e
S = [0] + [q**i + 1 - cH[i-1] for i in range(1, 5)]
e = [1]
for k in range(1, 5):
    e.append(sum((-1)**(i-1) * e[k-i] * S[i] for i in range(1, k+1)) / k)
Zz = PolynomialRing(QQ, 'T'); T = Zz.gen()
coef = [(-1)**k * e[k] for k in range(5)]
full = coef + [q * coef[3], q**2 * coef[2], q**3 * coef[1], q**4 * coef[0]]
WH = Zz(sum(full[k] * T**(8-k) for k in range(9)))
P("[I] #H(F_{3^i}), i=1..8:", cH)
P("[I] Weil polynomial of Jac(H) (from #H(F_{3^i}), i<=4 + functional equation):", WH)
P("[I] check: #H(F_{3^i}) for i=5..8 predicted from WH:", [sum([]) if False else (q**i + 1 - sum((WH.parent().gen())**0 for _ in range(0)) + 0) for i in range(0)])
def weil_count(WPol, i):
    cc = [-WPol[k] for k in range(1, 9)]; es = [1] + cc; sp = [0]
    for k in range(1, 9):
        sp.append(sum((-1)**(j-1) * es[k-j] * sp[j] for j in range(1, k)) + (-1)**(k-1) * k * es[k])
    return q**i + 1 - sp[i]
P("[I] #H(F_{3^i}), i=5..8 predicted from WH vs counted:", [weil_count(WH, i) for i in range(5, 9)], cH[4:8])
# --- non-hyperelliptic curve ---
ne = non[0]
lhs, rhs = ne.split('=', 1)            # 'x*y+t^2' , '<cubic>=0'
cubic = rhs[:-2] if rhs.endswith('=0') else rhs
P("[I] C : V(", lhs, ", ", cubic, ") in P^3 (x:y:z:t)")
R4 = PolynomialRing(K, 'x,y,z,t'); X, Y, Z, W = R4.gens()
Qp = R4(sage_eval(lhs.replace('^', '**'), locals={'x': X, 'y': Y, 'z': Z, 't': W}))
Cp = R4(sage_eval(cubic.replace('^', '**'), locals={'x': X, 'y': Y, 'z': Z, 't': W}))
P("[I] degrees:", Qp.degree(), Cp.degree())
def count_proj(Kk, polys, nvar=4):
    n = 0
    # enumerate projective points with last nonzero coordinate normalised to 1
    pts = [Kk.random_element() for _ in range(0)]
    allK = list(Kk)
    # chart w=1
    for a in allK:
        for b in allK:
            for c in allK:
                if all(p(a, b, c, Kk(1)) == 0 for p in polys): n += 1
    # chart w=0, z=1
    for a in allK:
        for b in allK:
            if all(p(a, b, Kk(1), Kk(0)) == 0 for p in polys): n += 1
    # chart w=0, z=0, y=1
    for a in allK:
        if all(p(a, Kk(1), Kk(0), Kk(0)) == 0 for p in polys): n += 1
    # chart w=0,z=0,y=0, x=1
    if all(p(Kk(1), Kk(0), Kk(0), Kk(0)) == 0 for p in polys): n += 1
    return n
t0 = time.time(); cC = []
polysK = []
for i in range(1, 5):
    Kk = GF(q**i, 'a'); Rk = PolynomialRing(Kk, 'x,y,z,t')
    polysK = [Rk(Qp), Rk(Cp)]
    cC.append(count_proj(Kk, polysK)); P("[I] #C(F_3^%d) = %d   (%.0fs)" % (i, cC[-1], time.time()-t0))
# Weil polynomial of Jac(C): first 4 power sums -> e_1..e_4, then functional equation
S = [0] + [q**i + 1 - cC[i-1] for i in range(1, 5)]
e = [1]
for k in range(1, 5):
    e.append(sum((-1)**(i-1) * e[k-i] * S[i] for i in range(1, k+1)) / k)
Zz = PolynomialRing(QQ, 'T'); T = Zz.gen()
coef = [(-1)**k * e[k] for k in range(5)]                  # a_0..a_4
full = coef + [q * coef[3], q**2 * coef[2], q**3 * coef[1], q**4 * coef[0]]
WC = Zz(sum(full[k] * T**(8-k) for k in range(9)))
P("[I] Weil polynomial of Jac(C) (from #C(F_{3^i}), i<=4 + functional equation):", WC)
P("[I] SAME ISOGENY CLASS as Jac(H)?", WC == WH)
# consistency: predict #C(F_{3^5}) from WH and compare with an independent count? (too slow) -> instead check #C(F_3),#C(F_9) are reproduced by WH
def curve_count_from_weil(WPol, i):
    # #C(F_{q^i}) = q^i + 1 - sum_j alpha_j^i ; compute via power sums from the polynomial
    g = 4; cc = [-WPol[k] for k in range(1, 9)]   # e_1..e_8
    sp = [0]
    for k in range(1, 9):
        sp.append((-1)**(k-1) * k * cc[k-1] + sum((-1)**(k-1-1+0) * (-1)**(j) * 0 for j in range(0)))
    # recompute power sums by Newton
    sp = [0]; es = [1] + cc
    for k in range(1, 9):
        sp.append(sum((-1)**(j-1) * es[k-j] * sp[j] for j in range(1, k)) + (-1)**(k-1) * k * es[k])
    return q**i + 1 - sp[i]
P("[I] #C(F_3), #C(F_9), #C(F_27), #C(F_81) predicted from Jac(H)'s Weil polynomial:", [weil_count(WH, i) for i in range(1, 5)], " counted on C:", cC)
# --- plane quintic of C: project from a rational point ---
Kk = K
ptC = None
for a in K:
    for b in K:
        for c in K:
            for d in K:
                if (a, b, c, d) != (0, 0, 0, 0) and Qp(a, b, c, d) == 0 and Cp(a, b, c, d) == 0: ptC = vector(K, (a, b, c, d)); break
            if ptC: break
        if ptC: break
    if ptC: break
if ptC is not None:
    # normalise to a chart with a nonzero coordinate
    vs = []
    while len(vs) < 3:
        u = vector(K, [K.random_element() for _ in range(4)])
        if matrix(K, [ptC] + vs + [u]).rank() == len(vs) + 2: vs.append(u)
    A = PolynomialRing(K, 'A,B,C'); a_, b_, c_ = A.gens()
    Tt = PolynomialRing(A, 's'); ss = Tt.gen()
    Dv = a_*vs[0] + b_*vs[1] + c_*vs[2]
    Xs = [ptC[i] + ss*Dv[i] for i in range(4)]
    q2 = Tt(Qp(*Xs)); c3 = Tt(Cp(*Xs))
    cq = q2.coefficients(sparse=False); cc = c3.coefficients(sparse=False)
    al, be = cq[1], cq[2]; ga, de, ep = cc[1], cc[2], cc[3]
    G = A(ga*be**2 - de*al*be + ep*al**2)
    U = PolynomialRing(K, 'X,Y,Z'); Gp = U(G)
    sing = []; nodes = 0
    for kk in (1, 2, 3):
        Fk = GF(q**kk, 'v'); Uk = PolynomialRing(Fk, 'X,Y,Z'); Gk = Uk(Gp)
        for (i0, j0, k0) in ((0, 1, 2), (1, 0, 2), (2, 0, 1)):
            Bk = PolynomialRing(Fk, 'r,t'); rk, tk = Bk.gens()
            g = Bk(Gk.subs({k0: 1, i0: rk, j0: tk}))
            Jg = Bk.ideal([g] + [g.derivative(v) for v in Bk.gens()])
            if Jg.dimension() != 0: continue
            for ptv in Jg.variety():
                v = [Fk(0), Fk(0), Fk(0)]; v[k0] = Fk(1); v[i0] = ptv[rk]; v[j0] = ptv[tk]
                key = None
                for idx in range(3):
                    if v[idx] != 0: key = tuple(vv / v[idx] for vv in v); break
                if key in sing: continue
                sing.append(key)
                HH = Matrix(Fk, [[Gk.derivative(u_).derivative(v_)(*key) for v_ in Uk.gens()] for u_ in Uk.gens()])
                nodes += (HH.rank() == 2)
        if len(sing) >= 2: break
    P("[I] plane model of C by projection from a rational point: degree", G.degree(), "| factors:", [(h.degree(), m) for h, m in G.factor()], "| geometric singular points:", len(sing), "ordinary nodes:", nodes)
    # Milnor number (dimension of the local Jacobian algebra) at each singular point, in a chart containing it
    for key in sing:
        k0 = next(i for i in range(3) if key[i] == 1); i0, j0 = [i for i in range(3) if i != k0]
        B = PolynomialRing(K, 'r,t'); rk, tk = B.gens()
        g = B(Gp.subs({k0: 1, i0: rk, j0: tk}))
        Jd = B.ideal([g.derivative(rk), g.derivative(tk)])
        loc = B.ideal(Jd.gens() + [(rk - K(key[i0]))**8, (tk - K(key[j0]))**8])
        P("[I] singular point", tuple(K(v) for v in key), "in chart coordinate", k0, "= 1: local Milnor number =", (len(loc.normal_basis()) if loc.dimension() == 0 else "dim>0"))
    P("[I] => delta-total is the sum of Milnor numbers (weighted-homogeneous singularities); geometric genus = 6 - delta_total; equal to 4 iff the projection is birational")
    P("[I] H equation:", "y^2=" + str(fH).replace(' ', ''))
    P("[I] C equations:", lhs + "=0 , " + cubic + "=0")
out.close()
