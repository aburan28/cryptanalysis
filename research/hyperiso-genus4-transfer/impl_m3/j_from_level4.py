# END-TO-END: evaluate Igusa's J using ONLY the level-4 null point Q[b] = Theta[0;b/4](0|tau/4)
# via the validated quartering identity (D1): V[al,b] = (1/16) sum_be (-1)^{al.be} Q[(b+2be) mod 4],
# then J = pi1^2+pi2^2+pi3^2-2(...) with the CKS cosets. Test on the CKS Example 2.2 Jacobian tau.
import numpy as np, itertools
tau22 = np.array([
 [ 0.16913+1.41714j, -0.81736-0.25138j, -0.05626-0.44830j,  0.24724+0.36327j],
 [-0.81736-0.25138j, -0.31319+0.67096j, -0.02813-0.57155j,  0.34132+0.40334j],
 [-0.05626-0.44830j, -0.02813-0.57155j,  0.32393+1.44947j, -0.96494-0.63753j],
 [ 0.24724+0.36327j,  0.34132+0.40334j, -0.96494-0.63753j,  0.62362+0.73694j]])
print("Im(tau22) eigenvalues:", np.round(np.linalg.eigvalsh(tau22.imag), 3))
def rows(M): return tuple(sum(M[i][j]<<i for i in range(4)) for j in (0,1))
m=[rows([[1,1],[0,0],[1,1],[0,0]]), rows([[0,1],[0,0],[0,0],[1,0]]), rows([[0,1],[0,0],[1,1],[1,1]])]
n=[rows([[0,1],[0,1],[0,1],[1,0]]), rows([[0,0],[0,0],[1,0],[1,1]]), rows([[0,1],[0,0],[1,1],[0,1]])]
add=lambda c,d:(c[0]^d[0],c[1]^d[1])
Ngrp=[((a*n[0][0])^(b*n[1][0])^(c*n[2][0]),(a*n[0][1])^(b*n[1][1])^(c*n[2][1])) for a in (0,1) for b in (0,1) for c in (0,1)]
cosets=[sorted(add(mi,x) for x in Ngrp) for mi in m]
B4 = list(itertools.product(range(4), repeat=4))
def level4_null(tau, N):
    tau4 = tau/4
    grid = np.array(list(itertools.product(range(-N,N+1), repeat=4)), dtype=float)
    Qg = np.einsum('ni,ij,nj->n', grid, tau4, grid4 := tau4, grid) if False else np.einsum('ni,ij,nj->n', grid, tau4, grid)
    e = np.exp(1j*np.pi*Qg)
    return {b4: np.sum(np.exp(2j*np.pi*(grid @ (np.array(b4,float)/4))) * e) for b4 in B4}
def V_from_Q(Q, al, b4):
    tot = 0j
    for be in range(16):
        sgn = (-1)**bin(al & be).count('1')
        b2 = tuple((b4[i] + 2*((be>>i)&1)) % 4 for i in range(4))
        tot += sgn * Q[b2]
    return tot/16
for N in (18, 24):
    Q = level4_null(tau22, N)
    pis = []
    for cs in cosets:
        p = 1.0+0j
        for (mp, mpp) in cs:            # characteristic (alpha,beta) with beta = mpp mod 2; lift b4 with b4 ≡ beta mod 2, use b4 = beta (0/1 -> 0/1, lift in 0..1)
            b4 = tuple((mpp>>i)&1 for i in range(4))
            p *= V_from_Q(Q, mp, b4)
        pis.append(p)
    p1,p2,p3 = pis
    J = p1*p1+p2*p2+p3*p3-2*(p1*p2+p1*p3+p2*p3)
    print("N=%d: pi = [%s]  |J| = %.3e  |J|/max^2 = %.3e  (direct evaluation gave 2.6e-5 / 3.8e-6)" % (
        N, ", ".join("%.3f"%abs(p) for p in pis), abs(J), abs(J)/max(abs(x) for x in pis)**2))
