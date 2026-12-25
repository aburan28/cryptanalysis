#!/usr/bin/env python3
"""Independent arithmetic replay of frozen final targets and branch controls."""
import argparse,hashlib,json
from pathlib import Path
from screen import Ops,base_build,direct_moments,fast_moments

def add(P,Q,p,a):
    if P is None:return Q
    if Q is None:return P
    x,y=P;u,v=Q
    if x==u and (y+v)%p==0:return None
    if x==u:
        lam=((3*x*x+a)*pow(2*y,-1,p))%p
    else:lam=((v-y)*pow(u-x,-1,p))%p
    z=(lam*lam-x-u)%p
    return z,(lam*(x-z)-y)%p

def scalar(P,k,p,a):
    R=None
    while k:
        if k&1:R=add(R,P,p,a)
        P=add(P,P,p,a);k>>=1
    return R

def generator(p,a,b):
    for x in range(p):
        z=(x*x*x+a*x+b)%p
        for y in range(p):
            if y*y%p==z and y:return x,min(y,p-y)
    raise AssertionError('generator absent')

def count_points(p,a,b):
    squares=[0]*p
    for y in range(p):squares[y*y%p]+=1
    return 1+sum(squares[(x*x*x+a*x+b)%p] for x in range(p))

def replay(micro,rho):
    assert micro['stage']=='final'
    rows=0;witnesses=0;orders=[]
    for c,d in zip(micro['curves'],rho['curves']):
        assert (c['p'],c['r'])==(d['p'],d['r'])
        p,a,b,r=(c[k] for k in ('p','a','b','r'))
        actual=count_points(p,a,b);assert actual==r;orders.append({'p':p,'count':actual})
        base,_=base_build(p,a,b,r);G=generator(p,a,b)
        assert scalar(G,r,p,a) is None
        for s,t in zip(c['samples'],d['controls']):
            Q=tuple(s['target']);assert Q==tuple(t['target'])
            for mode in ('plain','negation_aware'):
                assert scalar(G,t[mode]['log'],p,a)==Q
            assert t['plain']['log']==t['negation_aware']['log']
            if s['witness'] is not None:
                ix=s['witness'];assert len(ix)==6 and len(set(ix))==6
                V=None
                for j in ix:V=add(V,base[j],p,a)
                assert V==Q;witnesses+=1
            rows+=1
    return rows,witnesses,orders

def exceptions():
    p,a,b=101,2,3
    two=(100,0);assert (two[1]**2-two[0]**3-a*two[0]-b)%p==0
    assert add(two,two,p,a) is None
    base,_=base_build(5003,19,689,5011)
    P,Q=base[:2];minus=(P[0],-P[1]%5003)
    rows=[P,minus,None,Q,Q]
    cols=[P,minus,None,Q,Q]
    weights=[1,2,3,4,5]
    fast=fast_moments(Ops(5003),rows,cols,weights,19)
    direct=direct_moments(Ops(5003),rows,cols,weights,19)
    assert fast==direct
    own=[]
    for A in rows:
        v=0
        for C,w in zip(cols,weights):
            T=add(A,C,5003,19)
            v=(v+w*(0 if T is None else T[0]))%5003
        own.append(v)
    assert fast==own
    assert fast!=fast_moments(Ops(5003),rows,cols,weights[::-1],19)
    return {'repeated_abscissae':True,'all_equal_points':True,
            'opposite_points':True,'projective_infinity':True,
            'two_torsion':True,'wrong_weights_detected':True}

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--final',required=True)
    ap.add_argument('--rho',required=True);ap.add_argument('--output',required=True)
    args=ap.parse_args();m=json.load(open(args.final));r=json.load(open(args.rho))
    rows,witnesses,orders=replay(m,r)
    out={'schema':'implicit-displacement-audit/v1','rows':rows,
         'verified_witnesses':witnesses,'point_counts':orders,
         'exception_branches':exceptions(),
         'final_sha256':hashlib.sha256(Path(args.final).read_bytes()).hexdigest(),
         'rho_sha256':hashlib.sha256(Path(args.rho).read_bytes()).hexdigest()}
    Path(args.output).write_text(json.dumps(out,sort_keys=True,indent=2)+'\n')
    print(rows,'independently replayed logs,',witnesses,'six-sum witnesses')

if __name__=='__main__':main()
