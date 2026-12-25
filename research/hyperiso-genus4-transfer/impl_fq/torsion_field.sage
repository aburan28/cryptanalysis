# Over which F_{19^k} is the full 4-torsion of Jac(H) rational? (necessary field for a level-4 structure)
P = 19; K = GF(P); R.<x> = PolynomialRing(K)
a = [t % P for t in [-13,-9,-4,-1,2,5,11,14,20]]
f = prod(x - t for t in a)
H = HyperellipticCurve(f)
W = H.frobenius_polynomial()
print("Weil polynomial:", W)
# #J(F_{q^k}) = prod_i (1 - alpha_i^k) = resultant-like; compute via the Weil polynomial: W(x) = prod (x - alpha_i)
# so #J(F_{q^k}) = prod_i (1 - alpha_i^k) = (-1)^8 prod (alpha_i^k - 1) ; use powers via companion matrix
Wc = [ZZ(W[i]) for i in range(9)]   # coefficients c_0..c_8 (monic)
Mcomp = matrix(ZZ, 8, 8, lambda i, j: (1 if j == i-1 else 0) if i >= 1 else 0)
for i in range(8): Mcomp[i, 7] = -Wc[7-i]     # last column = -c_7, ..., -c_0 (top to bottom)
def order_J(k):
    # power sums s_m = sum_i alpha_i^{mk} = trace(Mcomp^{mk}); then Newton -> elementary symmetrics of alpha^k
    s = [0] + [ZZ((Mcomp**(m*k)).trace()) for m in range(1, 9)]
    e = [1] + [0]*8
    for n in range(1, 9):
        e[n] = ZZ((-1)**(n-1)) * (s[n] - sum((-1)**(j-1)*e[j]*s[n-j] for j in range(1, n))) // n
    return sum((-1)**j * e[j] for j in range(9))     # prod_i (1 - alpha_i^k) = sum_j (-1)^j e_j(alpha^k)
N1 = order_J(1)
print("check: #J(F_19) = %d ; #H(F_19) = %s (consistency: (q+1-#H)^2 - 2#H2 + 2q = ... skipped)" % (N1, H.count_points(1)))
for k in (1, 2, 4, 8, 16):
    N = order_J(k); v2 = ZZ(N).valuation(2)
    print("k=%2d: #J(F_{19^%d}) 2-adic valuation %d (need >= 8 for full rational 4-torsion) -> %s" % (k, k, v2, "YES" if v2 >= 8 else "no"))
