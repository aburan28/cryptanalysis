#!/usr/bin/env python3
"""Freeze-sized, counted relation-stage screen; no DLP solver is assumed."""
import argparse
import hashlib
import itertools
import json
import random
import tracemalloc
from collections import defaultdict

from screen import Ops, base_build, direct_moments, fast_moments, neg, pair_build, rhs

DEV=((5003,19,689,5011),(10009,20,583,10093))
FINAL=((20011,21,1717,19979),(40009,22,267,40111))
LABEL='implicit-displacement-micro-v1|20261225|'

def seed(s):return int(hashlib.sha256((LABEL+s).encode()).hexdigest(),16)

def target(p,a,b,label):
    op=Ops(p);rng=random.Random(seed(label));rejected=0
    while True:
        x=rng.randrange(p);y=op.sqrt(rhs(op,x,a,b))
        if y is None:rejected+=1;continue
        if rng.randrange(2):y=-y%p
        return (x,y),op.fp(),op.snap(),rejected

def exact_support(p,a,base):
    # Measurement-only exhaustive truth; never supplied to the candidate.
    op=Ops(p);seen=set()
    for idx in itertools.combinations(range(len(base)),6):
        P=None
        for i in idx:P=op.add(P,base[i],a)
        seen.add(P)
    seen.discard(None)
    return seen,len(seen)/(p-1)  # caller replaces denominator with subgroup r-1

def exact_lookup(p,a,Q,base,pairs,by_point,order):
    op=Ops(p);cols=[op.add(Q,neg(S,p),a) for _,S in pairs]
    cells=0;witness=None
    for i in order:
        I,S=pairs[i];A=neg(S,p)
        for j in range(i+1,len(pairs)):
            J=pairs[j][0]
            T=op.add(A,cols[j],a);cells+=1
            for k in by_point.get(T,()):
                K=pairs[k][0];idx=I+J+K
                if len(set(idx))!=6:continue
                V=None
                for h in idx:V=op.add(V,base[h],a)
                assert V==Q
                witness=tuple(sorted(idx));return witness,cells,op.fp(),op.snap()
    return witness,cells,op.fp(),op.snap()

def one_curve(p,a,b,r,n):
    base,bc=base_build(p,a,b,r)
    pairs,by_point,pc=pair_build(p,a,base)
    support,_=exact_support(p,a,base)
    p_rel=len(support)/(r-1)
    assert p_rel<=min(1,__import__('math').comb(len(base),6)/(r-1))
    rows=[neg(S,p) for _,S in pairs]
    samples=[]
    for t in range(n):
        Q,qcost,qcounts,rejected=target(p,a,b,f'{p}|{a}|{b}|{t}')
        op0=Ops(p);cols=[op0.add(Q,neg(S,p),a) for _,S in pairs]
        w=[1+seed(f'weight|{p}|{t}|{j}')%(p-1) for j in range(len(cols))]
        fast=Ops(p);tracemalloc.start()
        fv=fast_moments(fast,rows,cols,w,a)
        _,peak=tracemalloc.get_traced_memory();tracemalloc.stop()
        direct=Ops(p);dv=direct_moments(direct,rows,cols,w,a)
        assert fv==dv
        # The moment values have no known exact selector property. Order rows
        # deterministically, then use a complete exact scan on every miss.
        ranking=sorted(range(len(rows)),key=lambda i:(fv[i],i))
        witness,cells,exact_cost,ec=exact_lookup(p,a,Q,base,pairs,by_point,ranking)
        assert (witness is not None)==(Q in support)
        total=qcost+op0.fp()+fast.fp()+exact_cost
        samples.append(dict(target=Q,hit=witness is not None,witness=witness,
            cells=cells,field_ops=total,root_field_ops=qcost,
            shift_field_ops=op0.fp(),moment_field_ops=fast.fp(),
            exact_field_ops=exact_cost,direct_moment_field_ops=direct.fp(),
            moment_counts=fast.snap(),exact_counts=ec,peak_moment_bytes=peak,
            rejected_target_x=rejected))
    avg=sum(x['field_ops'] for x in samples)/n
    optimistic_relations=len(base)
    return dict(p=p,a=a,b=b,r=r,B=len(base),M=len(pairs),
        setup_field_ops=bc['fp_ops']+pc['fp_ops'],
        base_cost=bc,pair_cost=pc,support_size=len(support),
        p_rel=p_rel,N_relations_optimistic=optimistic_relations,
        cost_per_trial=avg,
        optimistic_relation_total=(bc['fp_ops']+pc['fp_ops']+
            avg*optimistic_relations/p_rel),rho_scale=r**0.5,
        samples=samples)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--stage',choices=('dev','final'),required=True)
    ap.add_argument('--targets',type=int,default=8);ap.add_argument('--output',required=True)
    args=ap.parse_args();assert args.targets>0
    curves=DEV if args.stage=='dev' else FINAL
    out=dict(schema='implicit-displacement-micro/v1',stage=args.stage,
        target_law='SHA256-seeded coordinate x rejection, random y sign; no scalar input',
        note='support enumeration is measurement-only, never an algorithm oracle',
        curves=[one_curve(*curve,args.targets) for curve in curves])
    with open(args.output,'w') as f:json.dump(out,f,sort_keys=True,indent=2);f.write('\n')
    for c in out['curves']:
        print(c['r'],c['B'],c['M'],round(c['p_rel'],4),
              round(c['cost_per_trial']),round(c['optimistic_relation_total']/c['rho_scale']))

if __name__=='__main__':main()
