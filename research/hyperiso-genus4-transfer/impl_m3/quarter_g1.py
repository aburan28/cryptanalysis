import numpy as np, itertools
def theta_gen(a, b, tau, N):
    grid = np.arange(-N, N+1, dtype=float).reshape(-1,1)
    q = (grid + a)**2 * tau
    return np.sum(np.exp(1j*np.pi*q + 2j*np.pi*(grid + a)*b))
tau = 0.3 + 1.7j
for b in range(4):
    lhs = theta_gen(0, b/4, tau/4, N=60)
    rhs = sum(theta_gen(al/2, b/2, tau, N=25) for al in (0,1))
    print("b=%d: Q=%.6f%+.6fi   sum_al V=%.6f%+.6fi   rel dev %.2e" % (b, lhs.real, lhs.imag, rhs.real, rhs.imag, abs(lhs-rhs)/abs(rhs) if abs(rhs)>1e-12 else -1))
