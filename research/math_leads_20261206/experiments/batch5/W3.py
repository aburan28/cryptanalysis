# W3: low-Hamming-weight factor base closure
import random, time
p = 2147483647; n = 2147487637
W = 10
# sample elements of S_10 uniformly: random x, accept if weight <= 10
random.seed(int(2026))
def inS(x): return bin(x).count('1') <= W
t0 = time.time()
S = []
while len(S) < 200000:
    x = random.randrange(p)
    if inS(x): S.append(x)
print("sampled |S| =", len(S), "in", round(time.time()-t0,1), "s")
# density estimate
cnt = 0
for _ in range(200000):
    if inS(random.randrange(p)): cnt += 1
density = cnt / 200000
print("density(S_10) ~", density, " (binomial pred:", sum(__import__('math').comb(31,k) for k in range(W+1))/2**31, ")")
# additive closure: a+b mod p in S
hits = 0; M = 500000
for _ in range(M):
    a = random.choice(S); b = random.choice(S)
    if inS((a + b) % p): hits += 1
print("closure rate:", hits, "/", M, "=", hits/M)
print("baseline (density):", density)
print("enrichment:", (hits/M)/density if density else None)
# curve-point enrichment: x-coordinates of E points
E_a, E_b = -3, 21
def is_on_curve_x(x):
    v = (x*x*x - 3*x + 21) % p
    # need v to be a QR; approximate with pow test on random sample
    return pow(v, (p-1)//2, p) != p-1 if v else True
cnt2 = 0; N2 = 100000
for _ in range(N2):
    if inS(random.randrange(p)) : pass
xs = [random.randrange(p) for _ in range(N2)]
on_curve = [x for x in xs if is_on_curve_x(x)]
frac = sum(1 for x in on_curve if inS(x))/len(on_curve)
print("curve-x enrichment in S:", frac, "vs density", density, "ratio:", frac/density)
