# Plane-model degrees and Diem's line-splitting heuristic (genus 4).
# sage plane_models.sage   ->  plane_models.out
import time, random as _rnd
out = open('/Volumes/SSD990/llm/tmp/opencode/hyperiso/plane_p2.out', 'w')
def P(*a):
    s = ' '.join(str(x) for x in a); print(s); out.write(s + '\n'); out.flush()
set_random_seed(20261129)

# ---------- 2. Hyperelliptic genus 4: RR spaces on the degree-9 plane model ----------
K = GF(1009)
Fz = PolynomialRing(K, 'X'); X = Fz.gen()
while True:
    f9 = Fz.random_element(9)
    if f9.degree() == 9 and f9.is_squarefree(): break
Fp3 = PolynomialRing(K, 'u,v,t'); u, v, t = Fp3.gens()
model = v**2*t**7 - sum(f9[i]*u**i*t**(9 - i) for i in range(10))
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

