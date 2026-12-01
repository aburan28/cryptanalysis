exec(open("rowflip_many.py").read().split("print(\"truth, 660")[0])
# Igusa J from the even level-(2,2) constants V[al, b] (b = base digits 0/1), CKS cosets
def rows_(M): return tuple(sum(M[i][j]<<i for i in range(4)) for j in (0,1))
m_=[rows_([[1,1],[0,0],[1,1],[0,0]]), rows_([[0,1],[0,0],[0,0],[1,0]]), rows_([[0,1],[0,0],[1,1],[1,1]])]
n_=[rows_([[0,1],[0,1],[0,1],[1,0]]), rows_([[0,0],[0,0],[1,0],[1,1]]), rows_([[0,1],[0,0],[1,1],[0,1]])]
add_ = lambda c,d:(c[0]^d[0],c[1]^d[1])
Ng=[((a*n_[0][0])^(b*n_[1][0])^(c*n_[2][0]),(a*n_[0][1])^(b*n_[1][1])^(c*n_[2][1])) for a in (0,1) for b in (0,1) for c in (0,1)]
cosets=[sorted(add_(mi,x) for x in Ng) for mi in m_]
def Jof(Vd):
    th = {}
    for (mp, mpp) in [c for cs in cosets for c in cs]:
        b4 = tuple((mpp>>i)&1 for i in range(4))     # base lift (digits 0/1)
        th[(mp,mpp)] = Vd[mp][b4]
    pis = []
    for cs in cosets:
        p = 1.0+0j
        for c in cs: p *= th[c]
        pis.append(p)
    p1,p2,p3 = pis
    return abs(p1*p1+p2*p2+p3*p3-2*(p1*p2+p1*p3+p2*p3))/max(abs(x) for x in pis)**2, pis
J0, pis0 = Jof(V)
print("J at the true start (hyperelliptic Jacobian): %.2e" % J0)
for al0 in range(16):
    Vb = {a2: V[a2].copy() for a2 in V}; Vb[al0] = Vb[al0]*(-1)
    Jb, pisb = Jof(Vb)
    print("row flip alpha=%2d : J = %.3e  %s" % (al0, Jb, "(invariant)" if Jb < 1e-8 else "CHANGED"))
