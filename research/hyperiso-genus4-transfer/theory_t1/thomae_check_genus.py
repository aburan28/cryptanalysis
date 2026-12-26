# Own numerical check (not from a source): for g=2,3,4 and p = 1 mod 4, are the classes of the
# first-kind Thomae products equal in F_p^*/(F_p^*)^2 ?  (needed for the level-2 null point to lie in P(F_{p^2}) when p=1 mod 4)
import random
from itertools import combinations
from functools import reduce
sd=lambda L: reduce(lambda a,b:a^b,L,frozenset())
def setup(g):
    q=[frozenset([2*i-1,2*i]) for i in range(1,g+1)]
    p=[frozenset(list(range(1,2*i))+[2*g+1]) for i in range(1,g+1)]
    basis=q+p; N=2*g
    elt=lambda m: sd([basis[k] for k in range(N) if m>>k&1])
    coord={elt(m):m for m in range(1<<N)}
    xy=lambda m: ([m>>k&1 for k in range(g)],[m>>(g+k)&1 for k in range(g)])
    U={'inf'}
    for i in range(1,2*g+2):
        x,y=xy(coord[frozenset([j for j in range(1,2*g+2) if j!=i])])
        if sum(a*b for a,b in zip(x,y))%2: U.add(i)
    fk=[]
    for mask in range(1<<g):
        S=elt(mask); fk.append((mask,S,sd([S,U]),len(sd([S,U]))))
    return U,fk
for g in (2,3,4):
    U,fk=setup(g)
    print("g=%d: U=%s ; first-kind points with #T=g+1: %d/%d"%(g,sorted(U,key=str),sum(1 for m,S,T,l in fk if l==g+1),len(fk)))
    for p in (65537,1000000007*0+ 104729, 999983):   # 1 mod 4 primes: 65537, 104729 (1 mod 4), 999983? check
        if p%4!=1: continue
        res=[]
        for trial in range(5):
            b=[0]+random.sample(range(1,p),2*g+1)
            cls=set()
            for mask,S,T,l in fk:
                if l!=g+1: continue
                Tf=T-{'inf'}; F=set(range(1,2*g+2))-{'inf'}
                d=1
                for i in Tf:
                    for j in F-Tf: d=d*(b[i]-b[j])%p
                sgn=(-1)**len(S&U)
                cls.add(pow((sgn*pow(d,p-2,p))%p,(p-1)//2,p))
            res.append(len(cls)==1)
        print("   p=%d (1 mod 4): all 2^g first-kind products in one square class? %s"%(p,res))
