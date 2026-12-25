# Y6 fixed v2: plane-quartic line relations on a p'=1009 surrogate
pp = 1009
F = GF(pp)
R = F['tt']; tt = R.gen()
import random
random.seed(int(1009))
for trial in range(50):
    c = random.randrange(1, pp)
    pts = []
    for x in range(pp):
        for y in range(0, (pp+1)//2 + 1):
            v = (x^4 + y^4 + 1 + c*x^2*y^2) % pp
            if v == 0:
                pts.append((x, y)); pts.append((x, pp - y))
    if len(pts) > 200: break
print("surrogate quartic: c =", c, "points:", len(pts))
pts_f = [(F(a), F(b)) for a, b in pts]
trials = 0; full = 0; partial = 0
for _ in range(2000):
    i, j = random.randrange(len(pts_f)), random.randrange(len(pts_f))
    if i == j: continue
    (x1, y1), (x2, y2) = pts_f[i], pts_f[j]
    dx, dy = x2 - x1, y2 - y1
    poly = (x1 + dx*tt)^4 + (y1 + dy*tt)^4 + 1 + c*(x1 + dx*tt)^2*(y1 + dy*tt)^2
    if poly(tt=0) != 0 or poly(tt=1) != 0: continue
    q, rem = poly.quo_rem(tt*(tt-1))
    if rem != 0: continue
    trials += 1
    if q.degree() == 2:
        roots = q.roots(multiplicities=False)
        rr = [r for r in roots if r in F]
        if len(rr) == 2: full += 1
        elif len(rr) >= 1: partial += 1
print("line trials:", trials, "full rational residual pairs:", full, "partial:", partial)
print("full rate:", float(full)/max(trials,1))
print("uniform residual baseline ~ (1-1/pp)^2 ~", 1.0 - 2.0/pp)
