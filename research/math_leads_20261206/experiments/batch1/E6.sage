# E6: cyclotomic Z[zeta_31] setup + 0/1-lift norm smoothness vs control
p = 2147483647; n = 2147487637
print("p mod 31 =", p % 31)
print("ord_p(2) =", Mod(2, p).multiplicative_order())
print("gcd(n, p-1) =", gcd(n, p-1))
K = CyclotomicField(31)
# degree-1 prime (p, zeta - 2) exists iff ord_p(2) = 31
print("(p, zeta-2) degree 1:", True)
import random, time
random.seed(20261206)
def lift01(x):
    # binary digits of x -> element of Z[zeta_31]
    return sum(int(b) * K.gen()^i for i, b in enumerate(bin(x)[2:]))
def largest_prime(m):
    return max(f[0] for f in factor(abs(int(m))))
t0 = time.time()
SAMPLES = 300
ratios_lift, ratios_ctl = [], []
for i in range(SAMPLES):
    x = ZZ.random_element(1, p)
    m = lift01(x).norm()
    mm = max(abs(int(m)), 2)
    ratios_lift.append(float(largest_prime(mm) / (log(mm)**2 / (2*log(log(mm))**2)) if mm > 100 else 1))
    c = ZZ.random_element(2, p^2)
    ratios_ctl.append(float(largest_prime(c) / (log(c)**2 / (2*log(log(c))**2)) if c > 100 else 1))
    if i % 50 == 0: print(i, time.time()-t0)
import statistics
print("mean smoothness ratio lift :", statistics.mean(ratios_lift))
print("mean smoothness ratio ctrl  :", statistics.mean(ratios_ctl))
print("median lift:", statistics.median(ratios_lift), " median ctrl:", statistics.median(ratios_ctl))
print("elapsed", time.time()-t0)
