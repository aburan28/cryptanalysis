# Are the first-kind signs exactly (-1)^{wt(eps)} (the dictionary's claim)?
# Test: a_eps^4 * (-1)^{wt(eps)} * D_eps  =  common complex constant, for all 16 eps.
import numpy as np, itertools as it, json
d = json.load(open("g4_data.json"))
tau = np.array([[complex(s.replace(" ","").replace("+-","-")) for s in row] for row in d["omega"]])
a_branch = d["a"]     # 9 finite branch points
def th(a, b, tau, N=12):
    a = np.asarray(a, float); b = np.asarray(b, float)
    grid = np.array(list(it.product(range(-N,N+1), repeat=4)), dtype=float)
    Q = np.einsum('ni,ij,nj->n', grid, tau, grid)
    w = tau @ a; c0 = a @ (tau @ a)
    q = Q + 2.0*(grid @ w) + c0
    return np.sum(np.exp(2j*np.pi*(grid @ b + a @ b)) * np.exp(1j*np.pi*q))
half = lambda m: np.array([(m>>i)&1 for i in range(4)], float)/2
zero4 = np.zeros(4)
def Dfun(eps):
    T = set([2*(k+1)-1 if eps[k]==0 else 2*(k+1) for k in range(4)])
    dd = 1
    for i in T:
        for j in set(range(1,10))-T: dd *= (a_branch[i-1]-a_branch[j-1])
    return dd
rats = []
for eps in range(16):
    w = bin(eps).count('1')
    a4 = th(half(eps), zero4, tau)**4
    rats.append(a4 * ((-1)**w) * Dfun([(eps>>k)&1 for k in range(4)]))
rats = np.array(rats)
print("a_eps^4 * (-1)^wt * D_eps :")
for eps in range(16):
    print("   eps=%s : %.6e %+.6ei" % (format(eps,'04b'), rats[eps].real, rats[eps].imag))
print("magnitude spread: %.2e ; phase spread: %.3e rad" % (
    (np.abs(rats).max()-np.abs(rats).min())/np.abs(rats).mean(), np.abs(np.angle(rats/rats[0])).max()))
print("VERDICT:", "EXPLICIT SIGN RULE CONFIRMED" if np.abs(np.angle(rats/rats[0])).max() < 1e-6 else "sign rule WRONG")
