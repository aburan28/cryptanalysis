"""Distribution of dW[16..19] over many BMM trials per injection position.
Uses explicit helper functions (an earlier inline version had a Python
precedence bug: & binds looser than +, so (...)&M+K[t] parsed as (...)&(M+K[t]))."""
import collections, sys
M = 0xFFFFFFFF
rotr = lambda x,n: ((x>>n)|(x<<(32-n))) & M
s0 = lambda x: rotr(x,7) ^ rotr(x,18) ^ (x>>3)
s1 = lambda x: rotr(x,17) ^ rotr(x,19) ^ (x>>10)
S0 = lambda x: rotr(x,2) ^ rotr(x,13) ^ rotr(x,22)
S1 = lambda x: rotr(x,6) ^ rotr(x,11) ^ rotr(x,25)
Ch  = lambda e,f,g: ((e & f) ^ ((~e) & g)) & M
Maj = lambda a,b,c: ((a & b) ^ (a & c) ^ (b & c)) & M
IV=[0x6a09e667,0xbb67ae85,0x3c6ef372,0xa54ff53a,0x510e527f,0x9b05688c,0x1f83d9ab,0x5be0cd19]
K=[0x428a2f98,0x71374491,0xb5c0fbcf,0xe9b5dba5,0x3956c25b,0x59f111f1,0x923f82a4,0xab1c5ed5,
   0xd807aa98,0x12835b01,0x243185be,0x550c7dc3,0x72be5d74,0x80deb1fe,0x9bdc06a7,0xc19bf174]

def step(st,t,w):
    a,b,c,d,e,f,g,h = st
    t1 = (h + S1(e) + Ch(e,f,g) + K[t] + w) & M
    t2 = (S0(a) + Maj(a,b,c)) & M
    return [(t1+t2)&M, a, b, c, (d+t1)&M, e, f, g]

def bmm(st,t,target):
    a,b,c,d,e,f,g,h = st
    t2 = (S0(a) + Maj(a,b,c)) & M
    t1 = (target - t2) & M
    return (t1 - h - S1(e) - Ch(e,f,g) - K[t]) & M

f=lambda x:(s0(x)-x)&M
tab={}; X=Y=None
for i in range(1<<22):
    x=(0x5a5a0000+i)&M; fx=f(x)
    if fx in tab and tab[fx]!=x: X,Y=tab[fx],x; break
    tab[fx]=x
delta=(Y-X)&M
N = int(sys.argv[1]) if len(sys.argv)>1 else 5000
print(f"delta=0x{delta:08x}  hw={bin(delta).count('1')}  trials per position={N}\n")

def run(p,n):
    acc={t:collections.Counter() for t in (16,17,18,19)}
    rs=0x12345678 ^ (p*0x9e3779b9)
    for _ in range(n):
        m1=[]
        for _ in range(16):
            rs^=(rs<<13)&M; rs^=rs>>7; rs^=(rs<<17)&M; m1.append(rs&M)
        m1[p]=X; m2=list(m1); m2[p]=Y
        st=list(IV); tgt=[]
        for t in range(16):
            st=step(st,t,m1[t]); tgt.append(st[0])
        st2=list(IV)
        for t in range(16):
            if t>p: m2[t]=bmm(st2,t,tgt[t])
            st2=step(st2,t,m2[t])
        w1,w2=list(m1),list(m2)
        for t in range(16,20):
            w1.append((s1(w1[t-2])+w1[t-7]+s0(w1[t-15])+w1[t-16])&M)
            w2.append((s1(w2[t-2])+w2[t-7]+s0(w2[t-15])+w2[t-16])&M)
        for t in (16,17,18,19): acc[t][(w2[t]-w1[t])&M]+=1
    return acc

print(" p |   W16 distinct/zeros |   W17 distinct/zeros |   W18 distinct/zeros |   W19 distinct/zeros")
for p in range(0,7):
    acc=run(p,N); cells=[]
    for t in (16,17,18,19):
        c=acc[t]; nz=c.get(0,0)
        s=f"{len(c):6d} / {nz:5d}" + ("  FORCED0" if len(c)==1 and nz==N else
                                       ("  FORCED " if len(c)==1 else "        "))
        cells.append(s)
    print(f" {p} | " + " | ".join(cells))
print("\nFORCED0 = dW[t] is 0 in every trial (condition automatically satisfied)")
