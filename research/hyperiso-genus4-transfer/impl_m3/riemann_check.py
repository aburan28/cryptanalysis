# Verify Cosset-Robert's Riemann relations (eq. (3)) at level n=4, z=0 (x1=y1=u1=v1=0):
# for i,j,k,l,m in Z(4)^4 with i+j+k+l = 2m (mod 4), i'=m-i etc., chi a character of Z(2):
#  (sum_{t in Z(2)} chi(t) Q[i+t] Q[j+t]) * (sum_t chi(t) Q[k+t] Q[l+t])
#     = (sum_t chi(t) Q[i'+t] Q[j'+t]) * (sum_t chi(t) Q[k'+t] Q[l'+t])
# where Q[b] = Theta[0; b/4](0|tau/4)  (the level-4 null point, C-R's theta_b(0)).
import numpy as np, itertools as it
def Qvals(tau, N=13):
    tau4 = tau/4
    grid = np.array(list(it.product(range(-N,N+1), repeat=4)), dtype=float)
    Qg = np.einsum('ni,ij,nj->n', grid, tau4, grid)
    e = np.exp(1j*np.pi*Qg)
    out = np.zeros((4,4,4,4), dtype=complex)
    for b in it.product(range(4), repeat=4):
        out[b] = np.sum(np.exp(2j*np.pi*(grid @ (np.array(b,float)/4))) * e)
    return out
r = np.random.default_rng(71)
A = r.uniform(-0.4,0.4,(4,4)); X = (A+A.T)/2
tau = X + 1j*np.diag(r.uniform(1.6,2.6,4))
Q = Qvals(tau)
T2 = [tuple(2*x for x in t0) for t0 in it.product(range(2), repeat=4)]  # Z(2) = {0,2}^4 inside Z(4)
def S(i, j, chi):
    tot = 0j
    for t in T2:
        sgn = (-1)**sum(t[k]*chi[k] for k in range(4))
        ii = tuple((i[k]+t[k]) % 4 for k in range(4))
        jj = tuple((j[k]+t[k]) % 4 for k in range(4))
        tot += sgn * Q[ii] * Q[jj]
    return tot
worst = 0; ntested = 0
rng = np.random.default_rng(5)
for trial in range(300):
    m = tuple(rng.integers(0,4,4)); i = tuple(rng.integers(0,4,4))
    j = tuple(rng.integers(0,4,4)); k = tuple(rng.integers(0,4,4))
    l = tuple(((2*m[dd] - i[dd] - j[dd] - k[dd]) % 4) for dd in range(4))   # enforce i+j+k+l = 2m
    chi = tuple(int(x) for x in rng.integers(0,2,4))
    ip = tuple((m[dd]-i[dd]) % 4 for dd in range(4)); jp = tuple((m[dd]-j[dd]) % 4 for dd in range(4))
    kp = tuple((m[dd]-k[dd]) % 4 for dd in range(4)); lp = tuple((m[dd]-l[dd]) % 4 for dd in range(4))
    lhs = S(i,j,chi)*S(k,l,chi); rhs = S(ip,jp,chi)*S(kp,lp,chi)
    if abs(lhs) > 1e-8*abs(Q.max())**2:
        worst = max(worst, abs(lhs-rhs)/abs(lhs)); ntested += 1
print("tested %d non-degenerate instances: max relative deviation = %.2e" % (ntested, worst))
print("VERDICT:", "RIEMANN RELATIONS (C-R eq.3) VALIDATED at level 4, z=0" if worst < 1e-10 else "FAILS")
