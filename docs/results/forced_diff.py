"""Direct test: for each injection position p, is some expansion difference
FORCED non-zero by construction, independent of the random message words?

Hypothesis: a condition dW[t]=0 is unsatisfiable when W[t]'s only differing
dependency is the injection word p itself, because then dW[t] = s0diff(W[p])
= delta exactly (the f-collision property), with no message-dependent term
left to cancel it.  delta != 0 by construction, so the condition can never hold.
"""
M = 0xFFFFFFFF
rotr = lambda x,n: ((x>>n)|(x<<(32-n))) & M
s0 = lambda x: rotr(x,7) ^ rotr(x,18) ^ (x>>3)
s1 = lambda x: rotr(x,17) ^ rotr(x,19) ^ (x>>10)
S0 = lambda x: rotr(x,2) ^ rotr(x,13) ^ rotr(x,22)
S1 = lambda x: rotr(x,6) ^ rotr(x,11) ^ rotr(x,25)
Ch = lambda e,f,g: (e&f) ^ (~e&g) & M
Maj = lambda a,b,c: (a&b) ^ (a&c) ^ (b&c)
IV=[0x6a09e667,0xbb67ae85,0x3c6ef372,0xa54ff53a,0x510e527f,0x9b05688c,0x1f83d9ab,0x5be0cd19]
K=[0x428a2f98,0x71374491,0xb5c0fbcf,0xe9b5dba5,0x3956c25b,0x59f111f1,0x923f82a4,0xab1c5ed5,
   0xd807aa98,0x12835b01,0x243185be,0x550c7dc3,0x72be5d74,0x80deb1fe,0x9bdc06a7,0xc19bf174]

def step(st,t,w):
    a,b,c,d,e,f,g,h = st
    t1=(h+S1(e)+Ch(e,f,g)+K[t]+w)&M; t2=(S0(a)+Maj(a,b,c))&M
    return [(t1+t2)&M,a,b,c,(d+t1)&M,e,f,g]
def bmm(st,t,target):
    a,b,c,d,e,f,g,h = st
    t2=(S0(a)+Maj(a,b,c))&M; t1=(target-t2)&M
    return (t1-h-S1(e)-Ch(e,f,g)-K[t])&M
def expand(m,r):
    w=list(m[:16])
    for t in range(16,r): w.append((s1(w[t-2])+w[t-7]+s0(w[t-15])+w[t-16])&M)
    return w

# f-collision by birthday search
f=lambda x:(s0(x)-x)&M
tab={}; X=Y=None
for i in range(1<<22):
    x=(0x5a5a0000+i)&M; fx=f(x)
    if fx in tab and tab[fx]!=x: X,Y=tab[fx],x; break
    tab[fx]=x
delta=(Y-X)&M
print(f"f-collision x=0x{X:08x} y=0x{Y:08x} delta=0x{delta:08x} hw={bin(delta).count('1')}\n")

def trial(p, seed):
    rs=seed^0xdeadbeef
    m1=[]
    for _ in range(16):
        rs^=(rs<<13)&M; rs^=rs>>7; rs^=(rs<<17)&M; m1.append(rs&M)
    m1[p]=X; m2=list(m1); m2[p]=Y
    st1=list(IV); h1=[list(st1)]
    for t in range(16): st1=step(st1,t,m1[t]); h1.append(list(st1))
    st2=list(IV)
    for t in range(16):
        if t>p: m2[t]=bmm(st2,t,h1[t+1][0])
        st2=step(st2,t,m2[t])
    w1,w2=expand(m1,20),expand(m2,20)
    return {t:(w2[t]-w1[t])&M for t in (16,17,18,19)}, sorted(i for i in range(16) if m1[i]!=m2[i])

print(" p  differing words            dW16      dW17      dW18      dW19   == delta?")
for p in range(0,7):
    rows=[trial(p,s) for s in (1,2,3)]
    ds=[r[0] for r in rows]; differ=rows[0][1]
    const={t:(len({d[t] for d in ds})==1) for t in (16,17,18,19)}
    eq={t:all(d[t]==delta for d in ds) for t in (16,17,18,19)}
    cells=" ".join(f"{ds[0][t]:08x}{'*' if const[t] else ' '}" for t in (16,17,18,19))
    marks=",".join(f"W{t}" for t in (16,17,18,19) if eq[t]) or "-"
    print(f" {p}  {str(differ):24s} {cells}  {marks}")
print("\n  * = identical across all three random seeds, i.e. FORCED by construction")
print("  last column = which differences equal delta exactly")
