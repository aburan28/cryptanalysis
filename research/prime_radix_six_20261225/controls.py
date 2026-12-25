#!/usr/bin/env python3
"""Cold same-target plain and negation-aware rho controls, counted in Fp."""
import argparse,json,random
from micro import Ops,seed,neg,rhs
def generator(op,a,b):
    for x in range(op.p):
        y=op.sqrt(rhs(op,x,a,b))
        if y is not None and y!=0:return x,min(y,op.p-y)
    raise AssertionError('no generator')

def rho_plain(op,fr,G,Q,a,r,child):
    rng=random.Random(seed(child))
    def step(state):
        P,u,v=state;bucket=0 if P is None else P[0]%3
        if bucket==0:return op.add(P,G,a),fr.A(u,1),v
        if bucket==1:return op.add(P,Q,a),u,fr.A(v,1)
        return op.add(P,P,a),fr.M(2,u),fr.M(2,v)
    for attempt in range(32):
        u,v=rng.randrange(r),rng.randrange(r)
        start=op.add(op.scalar(G,u,a),op.scalar(Q,v,a),a),u,v
        slow,fast=step(start),step(step(start))
        for _ in range(4*r):
            if slow[0]==fast[0]:
                den=fr.D(fast[2],slow[2])
                if den:
                    k=fr.M(fr.D(slow[1],fast[1]),fr.I(den))
                    if op.scalar(G,k,a)==Q:return k,attempt+1
                break
            slow,fast=step(slow),step(step(fast))
    raise RuntimeError('plain rho restart cap')

def rho_neg(op,fr,G,Q,a,r,child):
    rng=random.Random(seed(child));jumps=[]
    for _ in range(16):
        u,v=rng.randrange(r),rng.randrange(r)
        jumps.append((op.add(op.scalar(G,u,a),op.scalar(Q,v,a),a),u,v))
    def canon(state):
        P,u,v=state
        if P is not None and P[1]>op.p-P[1]:
            return neg(P,op.p),fr.D(0,u),fr.D(0,v)
        return state
    def step(state):
        P,u,v=state;bucket=0 if P is None else (P[0]+3*P[1])%16
        J,ju,jv=jumps[bucket]
        return canon((op.add(P,J,a),fr.A(u,ju),fr.A(v,jv)))
    for attempt in range(32):
        u,v=rng.randrange(r),rng.randrange(r)
        start=canon((op.add(op.scalar(G,u,a),op.scalar(Q,v,a),a),u,v))
        slow,fast=step(start),step(step(start))
        for _ in range(4*r):
            if slow[0]==fast[0]:
                den=fr.D(fast[2],slow[2])
                if den:
                    k=fr.M(fr.D(slow[1],fast[1]),fr.I(den))
                    if op.scalar(G,k,a)==Q:return k,attempt+1
                break
            slow,fast=step(slow),step(step(fast))
    raise RuntimeError('neg rho restart cap')

def cold_rho(method,p,a,b,Q,r,child):
    op,fr=Ops(p),Ops(r);G=generator(op,a,b);root_cost=op.fp()
    assert op.scalar(G,r,a) is None
    for outer in range(32):
        try:
            k,attempts=method(op,fr,G,Q,a,r,f'{child}:outer:{outer}')
            break
        except RuntimeError:continue
    else:raise RuntimeError('cold rho outer restart cap')
    assert op.scalar(G,k,a)==Q
    return {'log':k,'fp_ops':op.fp(),'fr_ops':fr.fp(),'root_fp_ops':root_cost,
            'counts':op.snap(),'fr_counts':fr.snap(),'attempts':attempts,'outer_attempts':outer+1}

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--micro',required=True);ap.add_argument('--output',required=True)
    args=ap.parse_args();micro=json.load(open(args.micro))
    out={'schema':'prime-radix-six-rho/v1','stage':micro['stage'],'curves':[]}
    for c in micro['curves']:
        rows=[]
        for i,s in enumerate(c['samples']):
            Q=tuple(s['Q']);p,a,b,r=(c[k] for k in ('p','a','b','r'))
            plain=cold_rho(rho_plain,p,a,b,Q,r,f'plain|{p}|{i}')
            negated=cold_rho(rho_neg,p,a,b,Q,r,f'neg|{p}|{i}')
            assert plain['log']==negated['log']==s['log']
            rows.append({'Q':Q,'plain':plain,'negation_aware':negated,
                         'selection_fp_ops':s['selection_fp_ops']})
        out['curves'].append({'p':c['p'],'r':c['r'],'controls':rows})
        print(c['r'],len(rows),'cold matched logs')
    with open(args.output,'w') as f:json.dump(out,f,sort_keys=True,indent=2);f.write('\n')

if __name__=='__main__':main()
