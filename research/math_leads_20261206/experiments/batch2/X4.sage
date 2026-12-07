# X4: Cayley circle-angle: does theta(x(P+Q)) have simple dependence on theta(x(P)), theta(x(Q))?
import random, time
p = 2147483647
F = GF(p); R.<u> = F[]
K2.<i> = F.extension(u^2 + 1)
E = EllipticCurve(F, [-3, 21])
def kappa(x):
    x = K2(x); return (x + i) / (x - i)
# theta: discrete log in the norm-one torus (order p+1 = 2^31, cyclic 2-group):
# find generator g of the angle group by Pohlig-Hellman bit by bit
# simpler: theta(y) = index of y in <g>; use the fact that the torus T = {kappa(x)}
# is cyclic of order 2^31; take g = kappa(3) and compute theta via 2-adic PH.
g = kappa(3)
# check order
print("ord(g) check (g^(2^31) == 1, g^(2^30) != 1):", g^(2^31) == 1, g^(2^30) != 1)
def theta(y):
    # Pohlig-Hellman in cyclic 2-group of order 2^31: 31 bit-by-bit steps
    # solve g^t = y, t in Z/2^31
    t = 0
    h = y
    for k in range(31):
        # h = g^t', find bit k
        hk = h^(2^(30-k))
        if hk == 1:
            bit = 0
        elif hk == -1:
            bit = 1
        else:
            return None
        if bit:
            t += 2^k
            h = h / g^(2^k)
    return t
random.seed(int(7))
t0 = time.time()
P = E.random_point()
th = theta(kappa(K2(P[0]))) if P[0] != 0 else None
print("theta(x(P)) sample:", th, "time:", time.time()-t0)
# now the dependence test: 2000 triples (P,Q,P+Q)
agree_xor = 0; agree_sum = 0; n = 0; t0 = time.time()
for _ in range(2000):
    P = E.random_point(); Q = E.random_point()
    if P[0] == 0 or Q[0] == 0: continue
    S = P + Q
    if S[0] == 0 or S == E(0): continue
    a = theta(kappa(K2(P[0]))); b = theta(kappa(K2(Q[0]))); c = theta(kappa(K2(S[0])))
    if None in (a, b, c): continue
    n += 1
    if (a ^^ b) == c: agree_xor += 1
    if (a + b) % (2^31) == c: agree_sum += 1
print("triples:", n, " xor-law hits:", agree_xor, " sum-law hits:", agree_sum)
print("uniform baselines: xor ~", n/2^31, " sum ~", n/2^31)
print("elapsed", time.time()-t0)
