# Plane-model degrees and Diem's line-splitting heuristic (genus 4).
# sage plane_models.sage   ->  plane_models.out
import time, random as _rnd
out = open('/Volumes/SSD990/llm/tmp/opencode/hyperiso/plane_p3.out', 'w')
def P(*a):
    s = ' '.join(str(x) for x in a); print(s); out.write(s + '\n'); out.flush()
set_random_seed(20261129)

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
for Ssize in (p3 // 5, p3 // 4):
    trials = 20000
    nfb, used, hits = run(Ssize, trials)
    pred = (nfb / p3)**3 / 6.0
    P("[3] |S|=%d |FB|=%d trials=%d fully-FB lines=%d empirical=%.5f heuristic=%.5f ratio=%.2f"
      % (Ssize, nfb, used, hits, hits / used, pred, (hits / used) / pred))
P("[3] threshold N >= 6^(1/4) p^(3/4) = %.0f for N relations from N^2 lines (r=(d-2)/(d-1)=3/4 -> exponent 4/3)"
  % (float(6)**0.25 * float(p3)**0.75))
out.close()
