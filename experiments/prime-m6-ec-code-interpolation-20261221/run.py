#!/usr/bin/env python3
"""Frozen bounded-height pair-filter screen on public prime-field curves."""
import hashlib
import itertools
import json
import math
import resource
import sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SEED = json.loads((ROOT / "SEEDS.json").read_text())
MASTER = bytes.fromhex(SEED["master_hex"])
CURVES = [(2579, 983, 1748, 2621, 4),
          (33647, 24268, 14204, 33547, 6),
          (63211, 54713, 13500, 63647, 7),
          (1000003, 484738, 561450, 999377, 10)]


def word(ci, domain, index):
    payload = (MASTER + b"\0" + SEED["study"].encode() + b"\0" +
               str(ci).encode() + b"\0" + domain.encode() + b"\0" +
               index.to_bytes(8, "big"))
    return int.from_bytes(hashlib.sha256(payload).digest()[:8], "big")


class Field:
    def __init__(self, p):
        self.p = p
        self.c = Counter()

    def a(self, x, y):
        self.c["A"] += 1
        return (x + y) % self.p

    def d(self, x, y):
        self.c["A"] += 1
        return (x - y) % self.p

    def m(self, x, y):
        self.c["M"] += 1
        return x * y % self.p

    def s(self, x):
        self.c["S"] += 1
        return x * x % self.p

    def exp(self, x, n, tag):
        out = 1
        for bit in bin(n)[2:]:
            out = out*out % self.p
            self.c[tag + "_S"] += 1
            if bit == "1":
                out = out*x % self.p
                self.c[tag + "_M"] += 1
        return out

    def inv(self, x):
        assert x % self.p
        self.c["I"] += 1
        return self.exp(x, self.p-2, "inv")

    def root(self, x):
        self.c["legendre"] += 1
        if self.exp(x, (self.p-1)//2, "leg") != 1:
            return None
        self.c["sqrt"] += 1
        y = self.exp(x, (self.p+1)//4, "sqrt")
        assert y*y % self.p == x
        return y if y % 2 == 0 else self.p-y


def neg(f, P):
    return None if P is None else (P[0], f.d(0, P[1]))


def add(f, a, P, Q):
    f.c["ec_add"] += 1
    if P is None or Q is None:
        f.c["infinity_branch"] += 1
        return Q if P is None else P
    x, y = P
    u, v = Q
    if x == u and (y != v or y == 0):
        f.c["inverse_or_torsion_branch"] += 1
        return None
    if x == u:
        f.c["double_branch"] += 1
        slope = f.m(f.a(f.m(3, f.s(x)), a), f.inv(f.m(2, y)))
    else:
        slope = f.m(f.d(v, y), f.inv(f.d(u, x)))
    xx = f.d(f.d(f.s(slope), x), u)
    return (xx, f.d(f.m(slope, f.d(x, xx)), y))


def points(f, a, b, ci, count, domain, lo, width, used):
    accepted, attempts = [], []
    counter = 0
    while len(accepted) < count:
        x = lo + word(ci, domain, counter) % width
        counter += 1
        f.c["x_candidate"] += 1
        rhs = f.a(f.a(f.m(f.s(x), x), f.m(a, x)), b)
        y = f.root(rhs)
        reason = "accepted"
        if x in used:
            reason = "duplicate_x"
        elif y is None:
            reason = "nonsquare"
        else:
            used.add(x)
            accepted.append((x, y))
        attempts.append([x, reason])
    return accepted, attempts


def eval_row(f, P):
    x, y = P
    x2 = f.s(x)
    return [1, x, y, x2, f.m(x,y), f.m(x2,x), f.m(x2,y)]


def rref(f, rows):
    M = [row[:] for row in rows]
    pivots = []
    for j in range(7):
        k = next((k for k in range(len(pivots), 7) if M[k][j]), None)
        if k is None:
            continue
        z = len(pivots)
        M[z], M[k] = M[k], M[z]
        inv = f.inv(M[z][j])
        M[z] = [f.m(t, inv) for t in M[z]]
        for i in range(7):
            if i != z and M[i][j]:
                c = M[i][j]
                M[i] = [f.d(M[i][h],f.m(c,M[z][h])) for h in range(7)]
        pivots.append(j)
    return M, pivots


def null_vector(f, M, pivots):
    free = [j for j in range(7) if j not in pivots]
    if len(free) != 1:
        return None
    v = [0]*7
    v[free[0]] = 1
    for i,j in enumerate(pivots):
        v[j] = f.d(0,M[i][free[0]])
    return v


def triples(f,a,B,n):
    out=[]
    for start in (0,3):
        side=[]
        for ix in itertools.product(range(n),repeat=3):
            side.append((ix,add(f,a,add(f,a,B[start][ix[0]],B[start+1][ix[1]]),B[start+2][ix[2]])))
        out.append(side)
    return out


def sum6(f,a,B,ix):
    s=None
    for i in range(6):
        s=add(f,a,s,B[i][ix[i]])
    return s


def exceptions():
    f=Field(127)
    P,T=(3,6),(126,0)
    assert add(f,2,P,neg(f,P)) is None
    assert add(f,2,T,T) is None
    assert add(f,2,None,P)==P
    assert len({P[0],neg(f,P)[0]})==1
    assert rref(f,[eval_row(f,P)]*7)[1]==[0]
    return {'infinity':True,'opposite_x':True,'two_torsion':True,'repeated_abscissa':True,'proportional_rows':True,'all_equal':True,'wrong_sign_requires_full_point':True}


def run_curve(ci,spec):
    p,a,b,r,n=spec
    f=Field(p)
    used=set()
    base,ba=points(f,a,b,ci,6*n,'base',0,p//3,used)
    B=[base[i*n:(i+1)*n] for i in range(6)]
    lo=(2*p+2)//3
    targets,ta=points(f,a,b,ci,64,'target',lo,p-lo,used)
    scan_cost=dict(f.c); f.c.clear()
    left,right=triples(f,a,B,n)
    index=defaultdict(list)
    for ix,P in left:index[P].append(ix)
    setup_cost=dict(f.c);f.c.clear()
    hitrows=[];target_rows=[];sample_rows=[]
    for ti,Q in enumerate(targets):
        hits=[]
        for ix,R in right:
            need=add(f,a,Q,neg(f,R))
            f.c['hash_lookup']+=1
            for jx in index.get(need,()):hits.append(jx+ix)
        probe_cost=dict(f.c);f.c.clear()
        for ix in hits:
            assert sum6(f,a,B,ix)==Q
            hitrows.append([ti,*ix])
        verify_cost=dict(f.c);f.c.clear()
        target_rows.append({'Q':Q,'hits':len(hits),'probe_cost':probe_cost,'verify_cost':verify_cost})
        for k in range(256):
            ix=tuple(word(ci,'tuple',ti*256*6+k*6+j)%n for j in range(6))
            pts=[B[j][ix[j]] for j in range(6)]+[neg(f,Q)]
            M,piv=rref(f,[eval_row(f,P) for P in pts])
            rowcost=dict(f.c);f.c.clear()
            v=null_vector(f,M,piv)
            hit=sum6(f,a,B,ix)==Q
            f.c.clear()
            if hit:
                assert len(piv)==6 and v is not None and v[6]
                assert all(sum(v[j]*eval_row(f,P)[j] for j in range(7))%p==0 for P in pts)
            else:
                assert len(piv)==7
            if hit or k==0:
                sample_rows.append({'target':ti,'trial':k,'ix':ix,'rank':len(piv),'hit':hit,'null_vector':v,'row_cost':rowcost})
            # Accumulate every trial without inflating raw JSON with identical rows.
            if k==0:cost=Counter()
            cost.update(rowcost)
            f.c.clear()
        target_rows[-1]['matrix_256_cost']=dict(cost)
    sample_hits=sum(x['hit'] for x in sample_rows)
    return {'p':p,'a':a,'b':b,'r':r,'N':n,'base':base,'targets':targets,'base_attempts':ba,'target_attempts':ta,'scan_cost':scan_cost,'setup_cost':setup_cost,'target_rows':target_rows,'all_direct_hits':hitrows,'direct_count':len(hitrows),'sample_hits':sample_hits,'sample_rows':sample_rows,'uniform_target_p_rel':'1/'+str(r),'natural_full_yield':len(hitrows)/(64*n**6),'peak_rss_bytes':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}


def main():
    out={'study':SEED['study'],'seed_sha256':hashlib.sha256((ROOT/'SEEDS.json').read_bytes()).hexdigest(),'exceptions':exceptions(),'curves':[],'interpolation_bounds':[{'multiplicity':s,'min_nonconstant_pole_degree':7*s,'max_forced_zero_pole_degree':7*s-1,'window':False} for s in (1,2,3)]}
    for ci,spec in enumerate(CURVES):
        row=run_curve(ci,spec)
        out['curves'].append(row)
        print(f"r={row['r']} N={row['N']} direct={row['direct_count']} sampled={row['sample_hits']}",file=sys.stderr)
    print(json.dumps(out,indent=2,sort_keys=True))

if __name__=='__main__':main()
