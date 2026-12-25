#!/usr/bin/env python3
"""Frozen quadratic preimage-tree construction and signed 3+3 screen."""

import argparse
import hashlib
import itertools
import json
import resource
import sys
import time
from collections import defaultdict
from pathlib import Path


CURVES = [
    (4099, 3368, 1303, 4073, (2, 1636), 4),
    (65519, 35217, 65113, 65831, (0, 23000), 5),
    (131071, 35095, 108302, 131009, (1, 58832), 5),
    (524287, 45093, 323012, 524497, (0, 415214), 5),
]
KEYS = ("M", "S", "A", "I", "legendre", "sqrt")


class Field:
    def __init__(self, p):
        self.p = p
        self.reset()

    def reset(self):
        self.counts = dict.fromkeys(KEYS, 0)

    def add(self, x, y):
        self.counts["A"] += 1
        return (x + y) % self.p

    def sub(self, x, y):
        self.counts["A"] += 1
        return (x - y) % self.p

    def mul(self, x, y):
        self.counts["M"] += 1
        return x * y % self.p

    def sq(self, x):
        self.counts["S"] += 1
        return x * x % self.p

    def exp(self, x, e):
        out = 1
        while e:
            if e & 1:
                out = self.mul(out, x)
            e >>= 1
            if e:
                x = self.sq(x)
        return out

    def inv(self, x):
        assert x % self.p
        self.counts["I"] += 1
        return self.exp(x, self.p - 2)

    def lift(self, a, b, x):
        rhs = self.add(self.add(self.mul(self.sq(x), x), self.mul(a, x)), b)
        if rhs == 0:
            return x, 0
        self.counts["legendre"] += 1
        if self.exp(rhs, (self.p - 1) // 2) != 1:
            return None
        assert self.p % 4 == 3
        self.counts["sqrt"] += 1
        y = self.exp(rhs, (self.p + 1) // 4)
        assert self.sq(y) == rhs
        return x, y if y % 2 == 0 else self.p - y


def fp(c):
    return c["M"] + c["S"] + c["A"]


def branches():
    return dict.fromkeys(("identity", "inverse", "doubling", "ordinary"), 0)


def add(F, a, P, Q, B):
    if P is None or Q is None:
        B["identity"] += 1
        return Q if P is None else P
    x, y = P
    u, v = Q
    if x == u:
        if F.add(y, v) == 0:
            B["inverse"] += 1
            return None
        assert y == v and y != 0
        B["doubling"] += 1
        lam = F.mul(F.add(F.mul(3, F.sq(x)), a), F.inv(F.mul(2, y)))
    else:
        B["ordinary"] += 1
        lam = F.mul(F.sub(v, y), F.inv(F.sub(u, x)))
    z = F.sub(F.sub(F.sq(lam), x), u)
    return z, F.sub(F.mul(lam, F.sub(x, z)), y)


def neg(P, p):
    return None if P is None else (P[0], -P[1] % p)


def mul(F, a, P, k, B):
    out = None
    while k:
        if k & 1:
            out = add(F, a, out, P, B)
        k >>= 1
        if k:
            P = add(F, a, P, P, B)
    return out


def draw(mod, tag, start=0):
    limit = (1 << 256) // mod * mod
    nonce = start
    while True:
        word = int.from_bytes(hashlib.sha256(f"{tag}/{nonce}".encode()).digest(), "big")
        if word < limit:
            return word % mod, nonce
        nonce += 1


def legendre_nonzero(F, z):
    if z == 0:
        return False
    F.counts['legendre'] += 1
    return F.exp(z, (F.p - 1)//2) == 1


def sqrt_even(F, z):
    assert z and F.p % 4 == 3
    F.counts['sqrt'] += 1
    y = F.exp(z, (F.p + 1)//4)
    assert F.sq(y) == z
    return y if y % 2 == 0 else F.p-y


def construct_tree(F, a, b, r, G, depth):
    p=F.p
    t0,_=draw(p,f'prime-m6-quadratic-tree/1/root/{r}')
    leaves=[t0]
    maps=[]
    stages=[]
    hash_draws=1
    full=True
    final_base=None
    for level in range(1,depth+1):
        before=F.counts.copy()
        offset,_=draw(p,f'prime-m6-quadratic-tree/1/d-offset/{r}/{level}')
        step0,_=draw(p-1,f'prime-m6-quadratic-tree/1/d-step/{r}/{level}')
        step=step0+1
        hash_draws+=2
        attempts=0
        accepted=None
        for nonce in range(min(p,262144)):
            d=(offset+step*nonce)%p
            attempts+=1
            radicands=[]
            for t in leaves:
                z=F.sub(t,d)
                if not legendre_nonzero(F,z):
                    break
                radicands.append(z)
            if len(radicands)==len(leaves):
                accepted=(d,[sqrt_even(F,z) for z in radicands])
                break
        if accepted is None:
            full=False
            stages.append({'level':level,'input_leaves':len(leaves),'attempts':attempts,
                           'success':False,'counts':{k:F.counts[k]-before[k] for k in KEYS}})
            break
        d, roots=accepted
        if level==depth:
            choices=[]
            for j in range(64):
                c,_=draw(p,f'prime-m6-quadratic-tree/1/final-c/{r}/{j}')
                hash_draws+=1
                xs=[F.add(c,z) for q in roots for z in (q,F.sub(0,q))]
                assert len(xs)==len(set(xs))
                points=[]
                for x in xs:
                    if x==G[0]:
                        continue
                    P=F.lift(a,b,x)
                    if P is not None:
                        points.append(P)
                choices.append((len(points),-j,c,xs,points))
            _,neg_index,c,leaves,final_base=max(choices,key=lambda v:(v[0],v[1]))
            selected_c_index=-neg_index
        else:
            c,_=draw(p,f'prime-m6-quadratic-tree/1/c/{r}/{level}')
            hash_draws+=1
            leaves=[F.add(c,z) for q in roots for z in (q,F.sub(0,q))]
            assert len(leaves)==len(set(leaves))
            selected_c_index=0
        maps.append((c,d))
        stages.append({'level':level,'input_leaves':len(roots),'attempts':attempts,
                       'success':True,'d':d,'c':c,'selected_c_index':selected_c_index,
                       'output_leaves':len(leaves),
                       'counts':{k:F.counts[k]-before[k] for k in KEYS}})
    if final_base is None:
        final_base=[]
        for x in leaves:
            if x!=G[0]:
                P=F.lift(a,b,x)
                if P is not None:
                    final_base.append(P)
    for x in leaves:
        y=x
        for c,d in reversed(maps):
            y=F.add(F.sq(F.sub(y,c)),d)
        assert y==t0
    assert len({P[0] for P in final_base})==len(final_base)
    return {'root':t0,'depth_requested':depth,'depth_built':len(maps),
            'full':full,'maps':maps,'leaves':leaves,'base':final_base,
            'stages':stages,'hash_draws':hash_draws,'counts':F.counts.copy()}


def target(F,a,b,r,G,base):
    F.reset()
    excluded={P[0] for P in base}|{G[0]}
    nonce=0
    while True:
        x,nonce=draw(F.p,f'prime-m6-quadratic-tree/1/Q/{r}',nonce)
        Q=F.lift(a,b,x)
        if Q is not None and x not in excluded:
            return Q,nonce,F.counts.copy()
        nonce+=1


def sources(F,a,r,G,Q):
    result=[]
    for i in range(8):
        F.reset()
        B=branches()
        nonce=0
        while True:
            u0,nonce=draw(r-1,f'prime-m6-quadratic-tree/1/source/{r}/{i}',nonce)
            u=u0+1
            T=add(F,a,Q,mul(F,a,G,u,B),B)
            if T is not None:
                result.append({'u':u,'nonce':nonce,'T':T,
                               'counts':F.counts.copy(),'branches':B})
                break
            nonce+=1
    return result


def signed_sum(F,a,base,ids,mask,B):
    result=None
    for j,i in enumerate(ids):
        P=neg(base[i],F.p) if mask&(1<<j) else base[i]
        result=add(F,a,result,P,B)
    return result


def direct33(F,a,base,source_rows):
    F.reset()
    B=branches()
    table=defaultdict(list)
    signed=[]
    for ids in itertools.combinations(range(len(base)),3):
        bits=sum(1<<i for i in ids)
        for mask in range(8):
            S=signed_sum(F,a,base,ids,mask,B)
            entry=(S,ids,bits,mask)
            table[S].append(entry)
            signed.append(entry)
    setup=F.counts.copy()
    query_total=dict.fromkeys(KEYS,0)
    rows=[]
    for item in source_rows:
        F.reset()
        overlap=0
        probes=0
        found=None
        for S,ids,bits,mask in signed:
            complement=add(F,a,item['T'],neg(S,F.p),B)
            probes+=1
            for S2,ids2,bits2,mask2 in table.get(complement,[]):
                if bits&bits2:
                    overlap+=1
                    continue
                assert add(F,a,S,S2,B)==item['T']
                labels=tuple(sorted((*ids,*ids2)))
                assert len(set(labels))==6
                found={'first_ids':ids,'first_mask':mask,'second_ids':ids2,
                       'second_mask':mask2,'six_ids':labels}
                break
            if found is not None:
                break
        counts=F.counts.copy()
        for k in KEYS:query_total[k]+=counts[k]
        rows.append({'hit':found is not None,'witness':found,
                     'probes':probes,'overlap':overlap,'counts':counts})
    return {'triple_entries':len(signed),'distinct_keys':len(table),
            'setup_counts':setup,'query_counts':query_total,
            'sources':rows,'branches':B}


def run_curve(spec):
    p,a,b,r,G,depth=spec
    began=time.perf_counter()
    F=Field(p)
    tree=construct_tree(F,a,b,r,G,depth)
    base=tree['base']
    Q,q_nonce,q_counts=target(F,a,b,r,G,base)
    src=sources(F,a,r,G,Q)
    probe=direct33(F,a,base,src)
    cold=fp(tree['counts'])+fp(q_counts)+sum(fp(s['counts']) for s in src)
    cold+=fp(probe['setup_counts'])+fp(probe['query_counts'])
    return {'p':p,'a':a,'b':b,'r':r,'G':G,'depth':depth,'tree':tree,
            'N':len(base),'Q':Q,'q_nonce':q_nonce,'q_counts':q_counts,
            'sources':src,'direct33':probe,'cold_fp_8':cold,
            'peak_rss_bytes':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*(1024 if sys.platform.startswith('linux') else 1),
            'wall_s':time.perf_counter()-began}


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--output',required=True)
    args=ap.parse_args()
    out={'schema':1,'mechanism':'adaptive quadratic preimage tree','curves':[]}
    for spec in CURVES:
        row=run_curve(spec)
        out['curves'].append(row)
        print(row['r'],row['tree']['depth_built'],row['N'],
              [s['attempts'] for s in row['tree']['stages']],
              sum(s['hit'] for s in row['direct33']['sources']),row['wall_s'],flush=True)
    path=Path(args.output)
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    main()


