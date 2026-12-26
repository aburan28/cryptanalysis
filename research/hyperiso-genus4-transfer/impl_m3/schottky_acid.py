# Acid test: J on the KNOWN Jacobian period matrices of CKS Examples 2.2 and 2.5,
# and instrumented block cases. Uses only the 24 coset characteristics.
import numpy as np, itertools

def rows(M): return tuple(sum(M[i][j]<<i for i in range(4)) for j in (0,1))
m=[rows([[1,1],[0,0],[1,1],[0,0]]), rows([[0,1],[0,0],[0,0],[1,0]]), rows([[0,1],[0,0],[1,1],[1,1]])]
n=[rows([[0,1],[0,1],[0,1],[1,0]]), rows([[0,0],[0,0],[1,0],[1,1]]), rows([[0,1],[0,0],[1,1],[0,1]])]
dot=lambda a,b: bin(a&b).count('1')%2
add=lambda c,d:(c[0]^d[0],c[1]^d[1])
Ngrp=[((a*n[0][0])^(b*n[1][0])^(c*n[2][0]),(a*n[0][1])^(b*n[1][1])^(c*n[2][1])) for a in (0,1) for b in (0,1) for c in (0,1)]
cosets=[sorted(add(mi,x) for x in Ngrp) for mi in m]
alls=[c for cs in cosets for c in cs]
assert all(dot(c[0],c[1])==0 for c in alls) and len(set(alls))==24

def theta(c, tau, N):
    a = np.array([(c[0]>>i)&1 for i in range(4)], dtype=float)/2.0
    b = np.array([(c[1]>>i)&1 for i in range(4)], dtype=float)/2.0
    grid = np.array(list(itertools.product(range(-N,N+1), repeat=4)), dtype=float)
    Q = np.einsum('ni,ij,nj->n', grid, tau, grid)
    w = tau @ a; c0 = a @ (tau @ a)
    q = Q + 2.0*(grid @ w) + c0
    ph = np.exp(2j*np.pi*(grid @ b + a @ b))
    return np.sum(ph * np.exp(1j*np.pi*q))

def Jpi(tau, N=16, verbose=False):
    pis = []
    for cs in cosets:
        p = 1.0+0j
        for c in cs: p *= theta(c, tau, N)
        pis.append(p)
    p1,p2,p3 = pis
    J = p1*p1+p2*p2+p3*p3-2*(p1*p2+p1*p3+p2*p3)
    if verbose:
        print("   pi = [%s]  |J| = %.3e   |J|/max^2 = %.3e" % (", ".join("%.4f%+.4fi"%(p.real,p.imag) for p in pis), abs(J), abs(J)/max(abs(x) for x in pis)**2))
    return J, pis

# CKS Example 2.2: Riemann matrix of y^5 + x^3 - 1 = 0 (genus 4)
tau22 = np.array([
 [ 0.16913+1.41714j, -0.81736-0.25138j, -0.05626-0.44830j,  0.24724+0.36327j],
 [-0.81736-0.25138j, -0.31319+0.67096j, -0.02813-0.57155j,  0.34132+0.40334j],
 [-0.05626-0.44830j, -0.02813-0.57155j,  0.32393+1.44947j, -0.96494-0.63753j],
 [ 0.24724+0.36327j,  0.34132+0.40334j, -0.96494-0.63753j,  0.62362+0.73694j]])
print("== CKS Example 2.2 (y^5+x^3-1, genus 4, known Jacobian) ==")
J1,_ = Jpi(tau22, N=16, verbose=True)
J1b,_ = Jpi(tau22, N=20)
print("   |J| at N=16: %.3e ; N=20: %.3e  -> expect ~1e-4..1e-5 (tau given to 5 decimals)" % (abs(J1), abs(J1b)))

# block cases, instrumented
def gen_tau(seed, blocks):
    r = np.random.default_rng(seed)
    X = np.zeros((4,4), dtype=complex); i0 = 0
    for b in blocks:
        X[i0:i0+b, i0:i0+b] = (r.uniform(-0.45,0.45,(b,b))+r.uniform(-0.45,0.45,(b,b)).T)/2
        i0 += b
    return X + 1j*np.diag([1.2,1.45,1.7,1.95])
for name, blocks in [("1+1+2",[1,1,2]), ("1+2+1",[1,2,1]), ("2+2",[2,2]), ("1+3",[1,3]), ("1+1+1+1",[1,1,1,1])]:
    tau = gen_tau(sum(blocks)*7+3, blocks)
    Jv, pis = Jpi(tau, N=9, verbose=True)
    # which theta constants vanish?
    zer = []
    for cs in cosets:
        for c in cs:
            t = theta(c, tau, 9)
            if abs(t) < 1e-9: zer.append(c)
    print("   %-9s vanishing coset thetas: %d   J=%s" % (name, len(zer), "ZERO" if abs(Jv)<1e-6*max(abs(x) for x in pis)**2 else "NONZERO"))
