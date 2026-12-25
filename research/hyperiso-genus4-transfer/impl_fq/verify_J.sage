# Independent C-side confirmation of the triple hit: explicit lattice quotient -> period matrix tau' ->
# theta constants by series -> Igusa/Schottky products (SCH.COSETS) -> J == 0 ?
import sys, itertools as it, numpy as np
sys.path.insert(0, "core"); import theta_maps as T, schottky as SCH
exec(open("verify_kernel.py").read().split("def theta_consts")[0])     # tau, GM, gamma_of, hnf_rows, symplectic_basis, quotient_period, Eform, ImI
def theta_all(tp, N):
    grid = np.array(list(it.product(range(-N, N + 1), repeat=4)), float)
    Q = np.einsum('ni,ij,nj->n', grid, tp, grid)
    out = {}
    for al in range(16):
        av = np.array([(al >> i) & 1 for i in range(4)], float) / 2
        q = Q + 2 * (grid @ (tp @ av)) + av @ (tp @ av)
        for be in range(16):
            if bin(al & be).count('1') % 2: continue
            bv = np.array([(be >> i) & 1 for i in range(4)], float) / 2
            out[(al, be)] = np.sum(np.exp(1j * np.pi * q) * np.exp(2j * np.pi * (grid @ bv + av @ bv)))
    return out
def J_of(V):   # the same combination as SCH.J_of: pi_i = products over the CKS cosets
    pis = []
    for cs in SCH.COSETS:
        p = 1.0 + 0j
        for (al, bp) in cs: p *= V.get((al, bp), 0.0)
        pis.append(p)
    p1, p2, p3 = pis
    return p1*p1 + p2*p2 + p3*p3 - 2*(p1*p2 + p1*p3 + p2*p3)
w = "Dshear01 T_22 S T_03 T_22"
G = gamma_of(w.split(" ")); Gt = G.T
KR = [np.concatenate([Gt[:4, i], Gt[4:, i]]) for i in range(4)]
tp, Gm = quotient_period(KR); assert tp is not None, "not isotropic"
print("tau' imaginary eigenvalues:", np.sort(np.linalg.eigvalsh(tp.imag)))
Vt = theta_all(tp, 10)
scale = max(abs(v) for v in Vt.values()); Vn = {k: v / scale for k, v in Vt.items()}
J = J_of(Vn); Js = J_of(theta_all(tp, 8)) if True else None
print("J(tau') with N=10: %.3e   (theta max %.3e, J/(max^32) %.2e)" % (abs(J), scale, abs(J) / scale ** 32))
# control: a generic non-Jacobian period matrix (start tau with a small generic perturbation?)
