# Annealing prototype for the START sign solver, over C with known ground truth (curve 1).
# Unknowns: zeta_S in mu_4 for the 126 nonzero even level-(2,2) constants (candidates zeta*trueV).
# Energy: sum of squared Riemann-relation violations (C-R eq. (3), level 4, z=0) on Q = sum_al V.
# Truth: all zeta = 1 (energy ~ 0). Any other zero = another valid structure (also acceptable).
import numpy as np, itertools as it, json, sys
d = json.load(open("../impl_m3/g4_data.json"))
tau = np.array([[complex(s.replace(" ","").replace("+-","-")) for s in row] for row in d["omega"]])
N = 12
grid = np.array(list(it.product(range(-N,N+1), repeat=4)), dtype=float)
Qg = np.einsum('ni,ij,nj->n', grid, tau, grid)
# all lifted V[al, b4] (b4 in (Z/4)^4, b/2 NOT reduced), vectorized per al
Vtrue = np.zeros((16, 256), dtype=complex)
B4 = list(it.product(range(4), repeat=4))
b4arr = np.array(B4, float)/2
for al in range(16):
    a = np.array([(al>>i)&1 for i in range(4)], float)/2
    w = tau @ a; c0 = a @ (tau @ a)
    q = Qg + 2.0*(grid @ w) + c0
    e = np.exp(1j*np.pi*q)
    for k4, b4 in enumerate(B4):
        Vtrue[al, k4] = np.sum(np.exp(2j*np.pi*(grid @ (b4arr[k4]) + a @ (b4arr[k4]))) * e)
