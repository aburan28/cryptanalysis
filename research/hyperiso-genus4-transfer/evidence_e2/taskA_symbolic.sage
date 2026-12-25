# Solve the Richelot correspondence identity symbolically:
#   f3(x) g3(x') + kap*(x-x')^2 = nu*( f1(x) g1(x') + f2(x) g2(x') )
# with nu = 1, pairing (1,2|3).  Unknowns: g1,g2,g3 (9 coeffs) + kap.
# 9 monomial equations (x^p x'^q, p,q in 0..2).
import sys
sys.path.insert(0, '/Volumes/SSD990/llm/tmp/opencode/hyperiso/evidence_e2')

R = PolynomialRing(QQ, ['a1','b1','c1','a2','b2','c2c','a3','b3','c3'],
                   order='degrevlex')
a1,b1,c1,a2,b2,c2c,a3,b3,c3 = R.gens()
F = R.fraction_field()

fs = [(a1,b1,c1),(a2,b2,c2c),(a3,b3,c3)]
K = {(2,0):1,(0,2):1,(1,1):-2}

unks = [var(f"G{i}{s}") for i in (1,2,3) for s in ('a','b','c')] + [var("kap")]
G = {1: unks[0:3], 2: unks[3:6], 3: unks[6:9]}
kap = unks[9]

eqs = []
for p in range(3):
    for q in range(3):
        f1p = fs[0][p]; f2p = fs[1][p]; f3p = fs[2][p]
        G1q = G[1][q]; G2q = G[2][q]; G3q = G[3][q]
        eq = (F(f3p)*G3q + kap*K.get((p,q),0)
              - (F(f1p)*G1q + F(f2p)*G2q))
        eqs.append(eq == 0)

sol = solve(eqs, unks, solution_dict=true)
print("number of solution dicts:", len(sol))
if sol:
    s = sol[0]
    for u in unks:
        if u in s: print(u, " = ", s[u])
        else: print(u, " = free")
