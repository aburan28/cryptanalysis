# Own numerical check (not from a source) of the Thomae dictionary a_eps^4 = c*(-1)^{wt(eps)}*D_eps^{-1},
# D_eps = prod_{i in T_eps, j in {1..9}\T_eps} (b_i - b_j),  T_eps = {2k-1 if eps_k=0 else 2k : k=1..4}
# for random genus-4 curves y^2 = prod (x-b_i) over F_p with 9 rational roots. Checks:
#  (i) the 16 classes (-1)^{wt}D^{-1} agree in F_p^*/(F_p^*)^2  [needed for a_eps in F_{p^2} for all p]
#  (ii) for p = 3 mod 4 they then automatically agree in F_p^*/(F_p^*)^4 inside F_{p^2}; for p = 1 mod 4 we also check (i).
import random
def D(eps,b,p):
    T={2*(k+1) if eps[k] else 2*(k+1)-1 for k in range(4)}; F=set(range(1,10))
    d=1
    for i in T:
        for j in F-T: d=d*(b[i]-b[j])%p
    return d
for p in (65537,10007,1000003,20011,2147483647):   # mix of 1 mod 4 (65537,10007? no 10007=3 mod 4,1000003=3 mod4,20011=3 mod4? check), ...
    pass
for p in (65537, 1000000007, 10007, 1000003, 9973):
    print("p=%d  p mod 4 = %d"%(p,p%4))
    for trial in range(3):
        b=[0]+random.sample(range(1,p),9)
        cls={}
        ok=True; cls4=set()
        for m in range(16):
            eps=[m>>k&1 for k in range(4)]
            d=D(eps,b,p)
            val=pow(((-1)**sum(eps)*d)%p,(p-1)//2,p)  # Legendre symbol of (-1)^{wt}*D (D^{-1} has the same square class); 1 or p-1
            cls[m]=val
        sq=set(cls.values())
        print("   trial %d: square classes of (-1)^{wt(eps)}*D_eps: %s  %s"%(trial,sq,"ALL EQUAL -> null point in P^15(F_{p^2})" if len(sq)==1 else "NOT all equal"))
