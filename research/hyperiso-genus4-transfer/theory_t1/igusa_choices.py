# Igusa's Schottky form: explicit choices from Chua-Kummer-Sturmfels, Thm 2.1 (arXiv:1707.08520), verified numerically.
# characteristic written as (m';m''), bits: coordinate 0 is the leftmost printed digit.
def rows(M): return tuple(sum(M[i][j]<<i for i in range(4)) for j in (0,1))
m=[rows([[1,1],[0,0],[1,1],[0,0]]), rows([[0,1],[0,0],[0,0],[1,0]]), rows([[0,1],[0,0],[1,1],[1,1]])]
n=[rows([[0,1],[0,1],[0,1],[1,0]]), rows([[0,0],[0,0],[1,0],[1,1]]), rows([[0,1],[0,0],[1,1],[0,1]])]
dot=lambda a,b: bin(a&b).count('1')%2
even=lambda c: dot(c[0],c[1])==0
e=lambda c: (-1)**dot(c[0],c[1])
add=lambda c,d:(c[0]^d[0],c[1]^d[1])
N=[]
for a in (0,1):
    for b in (0,1):
        for c in (0,1):
            N.append(((a*n[0][0])^(b*n[1][0])^(c*n[2][0]), (a*n[0][1])^(b*n[1][1])^(c*n[2][1])))
assert len(set(N))==8
s=lambda c:''.join(str((c[0]>>i)&1) for i in range(4))+';'+''.join(str((c[1]>>i)&1) for i in range(4))
m123=add(add(m[0],m[1]),m[2])
print("m_i:",[s(c) for c in m]); print("n_i:",[s(c) for c in n])
print("azygetic:", e(m[0])*e(m[1])*e(m[2])*e(m123)==-1, " (e(m1),e(m2),e(m3),e(m1+m2+m3)) =",(e(m[0]),e(m[1]),e(m[2]),e(m123)))
cos=[{add(mi,x) for x in N} for mi in m]
print("all 24 characteristics even:", all(even(c) for cs in cos for c in cs), " sizes:",[len(c) for c in cos], " pairwise disjoint:", not (cos[0]&cos[1] or cos[1]&cos[2] or cos[0]&cos[2]))
for i,cs in enumerate(cos):
    print("pi_%d = product of theta["%(i+1),"], ".join(sorted(s(c) for c in cs)),"]")
print("first-kind (m''=0) among the 24:",[s(c) for cs in cos for c in cs if c[1]==0])
print("N =",sorted(s(c) for c in N))
