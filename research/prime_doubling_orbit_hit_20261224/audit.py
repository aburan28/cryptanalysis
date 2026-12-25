#!/usr/bin/env python3
"""Independent affine-law replay of doubling-orbit raw rows and cold logs."""
import argparse
import json
from collections import defaultdict


def add(P,Q,a,p):
    if P is None: return Q
    if Q is None: return P
    x,y=P;u,v=Q
    if x==u:
        if (y+v)%p==0: return None
        slope=(3*x*x+a)*pow(2*y,-1,p)%p
    else:
        slope=(v-y)*pow(u-x,-1,p)%p
    z=(slope*slope-x-u)%p
    return z,(slope*(x-z)-y)%p


def scalar(P,n,a,p):
    ans=None
    while n:
        if n&1: ans=add(ans,P,a,p)
        n//=2
        if n: P=add(P,P,a,p)
    return ans


def audit(summary_path,raw_path):
    data=json.load(open(summary_path,encoding='utf-8'))
    by_p={c['p']:c for c in data['curves']}
    counts=defaultdict(lambda:[0,0])
    positive=[]
    stream=open(raw_path,encoding='utf-8')
    for line in stream:
        row=json.loads(line)
        c=by_p[row['p']]; p,a,r,G,Q=c['p'],c['a'],c['r'],tuple(c['G']),tuple(c['Q'])
        assert tuple(row['Q'])==Q and 0<row['beta']<r
        base={tuple(P):s for P,s in zip(c['base_points'],c['base_scalars'])}
        S=add(scalar(G,row['alpha'],a,p),scalar(Q,row['beta'],a,p),a,p)
        first=None
        for j in range(row['t']):
            if S is None or S in base:
                first=(j,None if S is None else base[S]);break
            S=add(S,S,a,p)
        assert bool(first)==row['hit']
        assert (first[0] if first else None)==row['j']
        assert (first[1] if first else None)==row['base_log']
        if first:
            k=row['log']
            assert 0<=k<r and scalar(G,k,a,p)==Q
            if first[1] is None:
                assert (row['alpha']+row['beta']*k)%r==0
            else:
                assert (pow(2,first[0],r)*(row['alpha']+row['beta']*k)-first[1])%r==0
            positive.append({'p':p,'t':row['t'],'trial':row['trial'],'log':k})
        counts[p,row['t']][0]+=1
        counts[p,row['t']][1]+=int(row['hit'])
    for c in data['curves']:
        p,a,r,G,Q=c['p'],c['a'],c['r'],tuple(c['G']),tuple(c['Q'])
        for label in ('rho_plain','rho_neg'):
            assert scalar(G,c[label]['log'],a,p)==Q
        if data['stage']=='development':
            for arm in c['arms']:
                assert counts[p,arm['t']]==[arm['trials'],arm['hits']]
                exact={0}
                for j in range(arm['t']):
                    inv=pow(2,-j,r)
                    exact.update(s*inv%r for s in c['base_scalars'])
                assert len(exact)==arm['support_size']
        else:
            candidate=c['candidate']
            assert counts[p,candidate['t']][0]==candidate['trials']
            assert counts[p,candidate['t']][1]==int(candidate['hit'])
            if candidate['hit']:
                assert candidate['log']==c['rho_plain']['log']
            else:
                assert scalar(G,candidate['fallback']['log'],a,p)==Q
    return {'schema':'prime-doubling-orbit-hit-audit/v1','stage':data['stage'],
            'raw_rows':sum(v[0] for v in counts.values()),'positive_rows':len(positive),
            'positive':positive}


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('summary');parser.add_argument('raw')
    args=parser.parse_args()
    print(json.dumps(audit(args.summary,args.raw),indent=2))
