# X6: formal-group cocycle from the mod-p^2 Hensel lift: is c(P) additive?
import random, time
p = 2147483647
p2 = p^2
F = GF(p)
E = EllipticCurve(F, [-3, 21])
def hensel_cocycle(x, y):
    # lift (x,y) to (xt, yt) mod p^2 with yt^2 = xt^3-3xt+21 mod p^2, xt = x
    # Newton on y: y1 = y + p*c, solve f(y+pc) = 0 mod p^2
    f = lambda yy: (yy^3 - 3*yy + 21)
    # for the curve: g(Y) = Y^2 - (x^3-3x+21); lift x fixed
    rhs = (x^3 - 3*x + 21) % p2
    # solve Y^2 = rhs mod p^2 with Y = y + p*c
    # (y + pc)^2 = y^2 + 2ypc mod p^2 = rhs => c = (rhs - y^2)/p * inverse(2y) mod p
    num = ((rhs - y^2) // p) % p
    c = (num * inverse_mod(2*y % p, p)) % p
    return c
random.seed(int(21))
t0 = time.time()
n = 0; agree = 0; near = 0
diffs = []
for _ in range(3000):
    P = E.random_point(); Q = E.random_point()
    if P == E(0) or Q == E(0): continue
    S = P + Q
    if S == E(0) or P[1] == 0 or Q[1] == 0 or S[1] == 0: continue
    cP = hensel_cocycle(int(P[0]), int(P[1]))
    cQ = hensel_cocycle(int(Q[0]), int(Q[1]))
    cS = hensel_cocycle(int(S[0]), int(S[1]))
    n += 1
    d = (cP + cQ - cS) % p
    diffs.append(min(d, p-d))
import statistics
print("triples:", n)
print("median |cP+cQ-cS| (as distance in F_p):", statistics.median(diffs))
print("mean:", statistics.mean(diffs))
print("fraction with |cP+cQ-cS| < p/1000 (near-additive):", sum(1 for d in diffs if d < p/1000)/n)
print("elapsed", time.time()-t0)
