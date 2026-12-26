# Quadratic form in the 9 PARTITION bits (incidence of the 4-subset), exact pairing, duplicate swaps.
import numpy as np, itertools as it, json
exec(open("sign_fit3.py").read().split("# swap the ambiguous")[0])   # reuse setup: th, r4, W, base, amb, signbit...
def featsS(S4):
    x = np.zeros(9, dtype=np.int8)
    for i in S4: x[i] = 1
    return np.array([x[i]*x[j] for i in range(9) for j in range(i, 9)], dtype=np.int8)
for combo in it.product([0,1], repeat=len(amb)):
    rows = [tuple(r) for r in base]
    for (grp_S, grp_c), sw in zip(amb, combo):
        i1 = next(i for i, r in enumerate(rows) if r[0] == grp_S[0])
        i2 = next(i for i, r in enumerate(rows) if r[0] == grp_S[1])
        c1, c2 = rows[i1][2], rows[i2][2]
        if sw:
            rows[i1] = (rows[i1][0], rows[i1][1], c2); rows[i2] = (rows[i2][0], rows[i2][1], c1)
    F = np.array([featsS(S4) for S4, T, c in rows], dtype=np.int8)
    B = np.array([signbit(S4, T, c) for S4, T, c in rows], dtype=np.int8)
    sol = solve_f2(F, B)
    print("swap %s: quadratic form in partition bits consistent on all 126: %s" % (combo, sol is not None))
    if sol is not None:
        k = 0
        print("   coefficients (upper triangle, row i = x_i x_j):")
        for i in range(9):
            print("     ", "".join(str(sol[k2]) for k2 in range(k, k+9-i)))
            k += 9-i
        break
