import numpy as np, itertools
def theta_slow(a, b, tau, N):
    a = np.asarray(a, float); b = np.asarray(b, float)
    tot = 0j
    for n in itertools.product(range(-N,N+1), repeat=4):
        v = np.array(n, float) + a
        tot += np.exp(1j*np.pi*(v @ (tau @ v)) + 2j*np.pi*(v @ b))
    return tot
def theta_vec(a, b, tau, N):
    a = np.asarray(a, float); b = np.asarray(b, float)
    grid = np.array(list(itertools.product(range(-N,N+1), repeat=4)), dtype=float)
    Q = np.einsum('ni,ij,nj->n', grid, tau, grid)
    w = tau @ a; c0 = a @ (tau @ a)
    q = Q + 2.0*(grid @ w) + c0
    return np.sum(np.exp(2j*np.pi*(grid @ b + a @ b)) * np.exp(1j*np.pi*q))
r = np.random.default_rng(21)
X = (r.uniform(-0.5,0.5,(4,4))+r.uniform(-0.5,0.5,(4,4)).T)/2
tau = X + 1j*np.diag(r.uniform(1.2,2.4,4))
a = np.array([0,0.5,0,0.5]); b = np.array([0.5,1.0,1.5,0.0])
print("slow :", theta_slow(a,b,tau,7))
print("vec  :", theta_vec(a,b,tau,7))
# also compare Q at tau/4
a0 = np.zeros(4); b4 = np.array([1,2,3,0])/4
print("Q slow:", theta_slow(a0,b4,tau/4,15))
print("Q vec :", theta_vec(a0,b4,tau/4,15))
