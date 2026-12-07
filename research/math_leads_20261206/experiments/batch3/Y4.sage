# Y4: multiplicative subgroup factor base x^3171 = 1: density and closure
p = 2147483647; n = 2147487637
F = GF(p); E = EllipticCurve(F, [-3, 21])
d = 3171
print("3171 divides p-1?", (p-1) % 3171 == 0, " (p-1)/3171 =", (p-1)//3171)
import random, time
random.seed(int(3171))
t0 = time.time()
inS = lambda y: pow(int(y), d, p) == 1
# density among curve x-coordinates vs uniform
hit_c = 0; N = 200000
pts = 0
for _ in range(N):
    x = random.randrange(p)
    v = (x^3 - 3*x + 21) % p
    if v == 0: continue
    pts += 1
    if inS(x): hit_c += 1
print("x in S density (uniform x):", hit_c, "/", pts, "=", float(hit_c)/max(pts,1))
print("expected:", 3171.0/p)
# product closure: x(P)*x(Q) in S for random curve points
pairs = 0; hit_p = 0
for _ in range(200000):
    P = E.random_point(); Q = E.random_point()
    if P[0] == 0 or Q[0] == 0: continue
    pairs += 1
    if inS(int(P[0]) * int(Q[0]) % p): hit_p += 1
print("x(P)x(Q) in S:", hit_p, "/", pairs, "=", float(hit_p)/max(pairs,1))
print("elapsed", time.time()-t0)
