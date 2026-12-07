# R2 test: is there a linear relation among the SQUARES of the theta constants
# (s_eps = square roots of the Thomae fourth powers) -> a_0^2 = a_1^2+a_2^2+a_3^2 type?
import random
p = 1000003  # 3 mod 4
F = GF(p); K.<I> = GF(p^2, modulus=x^2+1)
def sqrt_in_K(x):
    x = F(x)
    if x == 0: return [K(0)]
    if x^((p-1)//2) == 1:
        r = x^((p+1)//4); assert r^2 == x
        return [K(r), K(-r)]
    else:
        y = -x; assert y^((p-1)//2) == 1
        r = y^((p+1)//4)
        return [K(I*r), K(-I*r)]
# dictionary (correct bit order, from dict_g2.sage): T_eps finite part
Tmap = {(0,0):[1,3], (0,1):[2,3], (1,0):[1,4], (1,1):[2,4]}
def Dfun(eps, b):
    T = set(Tmap[tuple(eps)])
    d = F(1)
    for i in T:
        for j in set(range(1,6))-T: d *= (b[i]-b[j])
    return d
random.seed(int(11))
found = {}
ctrlcount = 0
for trial in range(10):
    b = [None]+random.sample(range(1,p),5)
    P = [F((-1)**sum(eps))/Dfun(eps,b) for eps in [(0,0),(0,1),(1,0),(1,1)]]
    # sanity: same square class?
    legs = set(x^((p-1)//2) for x in P)
    sq = [[sqrt_in_K(x)[0], -sqrt_in_K(x)[0]] for x in P]
    hits = []
    for s0 in sq[0][:1]:          # fix overall sign
        for s1 in sq[1]:
            for s2 in sq[2]:
                for s3 in sq[3]:
                    for c0 in (1,-1):
                        for c1 in (1,-1):
                            for c2 in (1,-1):
                                for c3 in (1,-1):
                                    if len(set([c0,c1,c2,c3]))==1: continue
                                    if c0*s0+c1*s1+c2*s2+c3*s3 == 0:
                                        hits.append((c0,c1,c2,c3))
    for h in hits: found[h]=found.get(h,0)+1
    # control: random permutation of the T map
    import itertools
    vals = list(Tmap.values()); random.shuffle(vals)
    Tmap2 = dict(zip([(0,0),(0,1),(1,0),(1,1)], vals))
    def Dfun2(eps, b):
        T = set(Tmap2[tuple(eps)]); d = F(1)
        for i in T:
            for j in set(range(1,6))-T: d *= (b[i]-b[j])
        return d
    P2 = [F((-1)**sum(eps))/Dfun2(eps,b) for eps in [(0,0),(0,1),(1,0),(1,1)]]
    sq2 = [[sqrt_in_K(x)[0], -sqrt_in_K(x)[0]] for x in P2]
    hc = 0
    for s0 in sq2[0][:1]:
        for s1 in sq2[1]:
            for s2 in sq2[2]:
                for s3 in sq2[3]:
                    for cs in itertools.product((1,-1),repeat=4):
                        if len(set(cs))==1: continue
                        if sum(c*s for c,s in zip(cs,[s0,s1,s2,s3]))==0: hc += 1
    ctrlcount += hc
    print("trial %d: square-class check %s ; linear relations among squares: %s" % (trial, "OK" if len(legs)==1 else legs, hits if hits else "NONE"))
print("summary of found relations (coeff pattern -> #trials):", found)
print("control (shuffled T map) total hits over 10 trials:", ctrlcount)
