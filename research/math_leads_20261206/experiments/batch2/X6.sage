# X6: formal-group cocycle from the mod-p^2 Hensel lift: is c(P) additive?
import random, time
p = int(2147483647)
p2 = p*p
F = GF(p)
E = EllipticCurve(F, [-3, 21])
def hensel_cocycle(x, y):
    rhs = (pow(x,3,p2) - 3*x + 21) % p2
    num = ((rhs - y*y) // p) % p
    c = (num * pow(2*y % p, p-2, p)) % p
    return c
random.seed(int(21))
t0 = time.time()
diffs = []
n = 0
for _ in range(3000):
    P = E.random_point(); Q = E.random_point()
    if P == E(0) or Q == E(0): continue
    S = P + Q
    if S == E(0) or int(P[1]) == 0 or int(Q[1]) == 0 or int(S[1]) == 0: continue
    cP = hensel_cocycle(int(P[0]), int(P[1]))
    cQ = hensel_cocycle(int(Q[0]), int(Q[1]))
    cS = hensel_cocycle(int(S[0]), int(S[1]))
    n += 1
    d = (cP + cQ - cS) % p
    diffs.append(min(d, p-d))
import statistics
diffs = [float(d) for d in diffs]
print("triples:", n)
print("median |cP+cQ-cS| (distance in F_p, uniform expectation ~ p/4 = %.3g):" % (p/4))
print("  ", statistics.median(diffs))
print("mean:", statistics.mean(diffs))
print("fraction with |cP+cQ-cS| < p/1000 (near-additive):", sum(1 for d in diffs if d < p/1000)/n)
print("elapsed", time.time()-t0)
