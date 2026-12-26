# Own construction (NOT from a source); numerically verified. g=4, B={1..9,inf}, G_B = even subsets mod complement.
from itertools import combinations
g=4; N=2*g
sd=lambda sets: __import__('functools').reduce(lambda a,b:a^b, sets, frozenset())
q=[frozenset([2*i-1,2*i]) for i in range(1,g+1)]
p=[frozenset(list(range(1,2*i))+[2*g+1]) for i in range(1,g+1)]
basis=q+p
elt=lambda m: sd([basis[k] for k in range(N) if m>>k&1])
coord={elt(m):m for m in range(1<<N)}
def xy(m): return ([m>>k&1 for k in range(g)],[m>>(g+k)&1 for k in range(g)])
# U_eta = {i in {1..2g+1} : e*(eta({i}))=-1} U {inf}   (Vincent Def 3.3 remark); e*(xi)=(-1)^{4 xi1.xi2}
U=set()
for i in range(1,2*g+2):
    x,y=xy(coord[frozenset([j for j in range(1,2*g+2) if j!=i])])  # class of {i,inf} = complement {1..9}\{i}
    if sum(a*b for a,b in zip(x,y))%2==1: U.add(i)
U.add('inf')
print("U_eta =",sorted(U,key=str)," #U =",len(U),"  (need #U = g+1 mod 4 =",5%4,")")
# verify property (5): e*(eta(S)) = (-1)^{(g+1-#(S o U))/2} for even S
B=set(range(1,2*g+2))|{'inf'}
cnt=0
for k in range(0,2*g+2,2):
    for c in combinations(sorted(B,key=str),k):
        S=frozenset(c)
        if 'inf' in S:
            S=sd([S,frozenset(B)])   # representative without inf
        x,y=xy(coord[S])
        es=sum(a*b for a,b in zip(x,y))%2
        SoU=sd([S,U])
        assert (len(SoU)-g-1)%2==0
        pred=(g+1-len(SoU))//2%2
        assert es==pred,(sorted(S),es,pred)
        cnt+=1
print("property (5) verified for",cnt,"even subsets")
# first-kind points and their partitions
print("first-kind (second half 0):  eps -> S -> T=S o U (|T| should be g+1 or -> a_eps=0)")
for mask in range(1<<g):
    S=elt(mask); T=sd([S,U])
    x,y=xy(coord[S]); assert not any(y)
    print("  eps=%s  S=%s  T=%s  |T|=%d %s"%(format(mask,'04b'),sorted(S),sorted(T,key=str),len(T),"" if len(T)==g+1 else "<-- VANISHES"))

# census: even subsets by parity of characteristic and by #(S o U)
from collections import Counter
par=Counter(); van=[]
for m in range(1<<N):
    S=elt(m); x,y=xy(m)
    e=sum(a*b for a,b in zip(x,y))%2   # 0 = even char, 1 = odd
    soU=len(sd([S,U]))
    par[(e, soU==g+1)]+=1
    if e==0 and soU!=g+1: van.append((sorted(S),m))
print("census (parity, nonvanishing?):",dict(par))
print("the vanishing EVEN 2-torsion points (hyperelliptic locus), as subsets and (x;y) coords:")
for S,m in van:
    x,y=xy(m); print("   S=%s  char=(%s ; %s)"%(S,''.join(map(str,x)),''.join(map(str,y))))
