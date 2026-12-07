# E6: cyclotomic Z[zeta_31] setup + 0/1-lift norm smoothness vs control
import math
p = 2147483647; n = 2147487637
print("p mod 31 =", p % 31)
print("ord_p(2) =", Mod(2, p).multiplicative_order())
print("gcd(n, p-1) =", gcd(n, p-1))
K = CyclotomicField(31)
z = K.gen()
import random, time, statistics
random.seed(int(20261206))
def lift01(x):
    return sum(int(b) * z^i for i, b in enumerate(bin(x)[2:]))
def lpf(m):
    return max(f[0] for f in factor(ZZ(abs(int(m)))))
t0 = time.time()
SAMPLES = 200
rl, rc = [], []
for i in range(SAMPLES):
    x = ZZ.random_element(1, p)
    m = lift01(x).norm()
    mm = ZZ(abs(int(m)))
    if mm > 100:
        rl.append(math.log(float(lpf(mm))) / math.log(float(mm)))
    c = ZZ.random_element(2, p^2)
    if c > 100:
        rc.append(math.log(float(lpf(c))) / math.log(float(c)))
    if i % 50 == 0: print(i, round(time.time()-t0, 1))
print("mean  log(lpf)/log(norm) lift :", statistics.mean(rl) if rl else None)
print("mean  log(lpf)/log(norm) ctrl  :", statistics.mean(rc) if rc else None)
print("median lift:", statistics.median(rl) if rl else None)
print("median ctrl:", statistics.median(rc) if rc else None)
print("lift norms smoother than control?", (statistics.median(rl) < statistics.median(rc)) if (rl and rc) else None)
print("elapsed", round(time.time()-t0,1))
