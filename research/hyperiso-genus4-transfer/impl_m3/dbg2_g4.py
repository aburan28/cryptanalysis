import numpy as np, itertools
r = np.random.default_rng(21)
X = (r.uniform(-0.5,0.5,(4,4))+r.uniform(-0.5,0.5,(4,4)).T)/2
tau = X + 1j*np.diag(r.uniform(1.2,2.4,4))
a = np.array([0,0.5,0,0.5]); b = np.array([0.5,1.0,1.5,0.0])
# term-by-term for a few n
grid = np.array(list(itertools.product(range(-2,3), repeat=4)), dtype=float)
Q = np.einsum('ni,ij,nj->n', grid, tau, grid)
w = tau @ a; c0 = a @ (tau @ a)
q_vec = Q + 2.0*(grid @ w) + c0
ph_vec = 2.0*(grid @ b + a @ b)
bad = 0
for k in range(len(grid)):
    n = grid[k]; v = n + a
    q_slow = v @ (tau @ v); ph_slow = v @ b
    if abs(q_vec[k]-q_slow) > 1e-9 or abs(ph_vec[k]-ph_slow) > 1e-9:
        bad += 1
        if bad <= 3:
            print("MISMATCH n=%s: q_vec=%s q_slow=%s ; ph_vec=%s ph_slow=%s" % (n, q_vec[k], q_slow, ph_vec[k], ph_slow))
print("mismatches:", bad, "of", len(grid))
print("tau=\n", tau)
print("c0 =", c0, " a@(tau@a) =", a @ (tau @ a), " a@tau@a =", a @ tau @ a)
