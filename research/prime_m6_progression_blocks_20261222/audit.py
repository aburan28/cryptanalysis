#!/usr/bin/env python3
"""Independent support and certificate replay; imports no producer source."""
from __future__ import annotations

from itertools import combinations_with_replacement, product
from pathlib import Path
from datetime import datetime, timezone
import hashlib
import json
import resource
import sys

HERE = Path(__file__).parent
DOMAIN = b'prime-m6-progression-blocks-v1'


def point(P):
    return None if P is None else tuple(P)


def plus(P, Q, a, p):
    if P is None: return Q
    if Q is None: return P
    x, y = P; z, w = Q
    if x == z and (y + w) % p == 0: return None
    if P == Q:
        num, den = (3*x*x+a) % p, (2*y) % p
    else:
        num, den = (w-y) % p, (z-x) % p
    assert den
    slope = num * pow(den, p-2, p) % p
    u = (slope*slope-x-z) % p
    return u, (slope*(x-u)-y) % p


def times(k, P, a, p):
    assert k >= 0
    R = None
    while k:
        if k & 1: R = plus(R, P, a, p)
        P = plus(P, P, a, p)
        k >>= 1
    return R


def sumpts(points, a, p):
    R = None
    for P in points: R = plus(R, P, a, p)
    return R


def on_curve(P, p, a, b):
    return P is None or (P[1]*P[1]-P[0]**3-a*P[0]-b) % p == 0


def digest(role, p, a, b, i, nonce):
    msg = DOMAIN+b'|'+role.encode()+b'|'+f'{p}|{a}|{b}|{i}|{nonce}'.encode()
    return hashlib.sha256(msg).digest()


def scalar(role, p, a, b, r, i, nonce):
    return 1 + int.from_bytes(digest(role,p,a,b,i,nonce),'big') % (r-1)


def draw_point(role,p,a,b,roots,i,forbidden):
    for nonce in range(10*p):
        h=digest(role,p,a,b,i,nonce)
        x=int.from_bytes(h[:16],'big') % p
        y=roots.get((x*x*x+a*x+b)%p)
        if y is None: continue
        if h[16]&1: y=(-y)%p
        P=(x,y)
        if P not in forbidden: return P,nonce
    raise AssertionError('coordinate stream exhausted')


def support(base, a, p):
    T={sumpts((base[i] for i in ids),a,p)
       for ids in combinations_with_replacement(range(len(base)),3)}
    S={sumpts((base[i] for i in ids),a,p)
       for ids in combinations_with_replacement(range(len(base)),6)}
    return T,S


def certificate(q, triple_scalars, G, Q, R, u, a, p, r):
    assert q['first'] in triple_scalars and q['second'] in triple_scalars
    assert q['log'] == (q['first']+q['second']-u)%r
    assert times(q['first']+q['second'],G,a,p)==R
    assert times(q['log'],G,a,p)==Q


def verify_curve(row, raw, controls):
    p,a,b,r,L,N=(row[k] for k in ('p','a','b','r','L','N'))
    assert (p,a,b,r,L,N)==tuple(raw[k] for k in ('p','a','b','r','L','N'))
    assert (4*a**3+27*b*b)%p and r not in (p,p+1)
    roots={}
    for y in range(p): roots.setdefault(y*y%p,y)
    order=1+sum(1 if v==0 else (2 if v in roots else 0)
                for v in ((x**3+a*x+b)%p for x in range(p)))
    assert order==r
    G=point(row['G'])
    assert on_curve(G,p,a,b) and G is not None and times(r,G,a,p) is None
    Pg,gn=draw_point('generator',p,a,b,roots,0,set())
    assert Pg==G and gn==row['G_nonce']
    blocks=[]; used=set()
    for j in range(3):
        for nonce in range(10*r):
            s=scalar('block',p,a,b,r,j,nonce)
            ss=[(s+t)%r for t in range(L)]
            if 0 in ss or any(x in used for x in ss):continue
            break
        assert ss==row['block_scalars'][j]
        assert nonce==row['block_draws'][j]['nonce']
        blocks.extend(ss);used.update(ss)
    pair=[]; seen=set()
    for i in range(N):
        for nonce in range(10*r):
            s=scalar('paired',p,a,b,r,i,nonce)
            if s not in seen:break
        pair.append(s);seen.add(s)
        assert nonce==row['paired_draws'][i]['nonce']
    assert pair==row['paired_scalars']
    bases={'blocks':[point(P) for P in row['structured_base']],
           'paired':[point(P) for P in row['paired_base']]}
    assert len(blocks)==len(pair)==N
    assert all(len(set(base))==N and all(on_curve(P,p,a,b) for P in base)
               for base in bases.values())
    for arm,ss in (('blocks',blocks),('paired',pair)):
        assert all(times(s,G,a,p)==P for s,P in zip(ss,bases[arm]))
    targets=[point(Q) for Q in row['targets']]
    forbidden=set(bases['blocks'])|set(bases['paired'])|{G}
    for i,Q in enumerate(targets):
        P,nonce=draw_point('target',p,a,b,roots,i,forbidden)
        assert (P,nonce)==(Q,row['target_draws'][i]['nonce'])
        forbidden.add(Q)
    support_sets={};triple_scalars={};hits={'blocks':0,'paired':0}
    for arm,ss in (('blocks',blocks),('paired',pair)):
        T,S=support(bases[arm],a,p)
        result=raw['arms'][arm]
        assert (len(T),len(S))==(result['T'],result['S'])
        assert result['p_rel']==len(S)/r
        assert result['known_base_log_rank']==N
        support_sets[arm]=S
        triple_scalars[arm]={sum(ss[i] for i in ids)%r
                             for ids in combinations_with_replacement(range(N),3)}
        assert len(triple_scalars[arm])==len(T)
    probes=raw['probes']
    assert len(probes)==1024
    assert [(z['target'],z['probe']) for z in probes]==list(product(range(4),range(256)))
    rejected_mutations=0
    hit_by_q={'blocks':[False]*4,'paired':[False]*4}
    for z in probes:
        qi,j=z['target'],z['probe']
        u=scalar('mask',p,a,b,r,qi,j)-1
        assert u==z['u']==row['masks'][qi][j]
        Q=targets[qi]
        R=plus(Q,times(u,G,a,p),a,p)
        assert R==point(z['R'])
        for arm in ('blocks','paired'):
            truth=R in support_sets[arm]
            seen=z['arms'][arm]
            assert seen['hit']==truth
            assert 0<=seen['lookups']<=raw['arms'][arm]['T']
            if truth:
                hits[arm]+=1;hit_by_q[arm][qi]=True
                certificate(seen,triple_scalars[arm],G,Q,R,u,a,p,r)
                altered=dict(seen);altered['log']=(seen['log']+1)%r
                try:certificate(altered,triple_scalars[arm],G,Q,R,u,a,p,r)
                except AssertionError:rejected_mutations+=1
                else:raise AssertionError('wrong scalar accepted')
            else:
                assert seen['log'] is None and seen['first'] is None and seen['second'] is None
    for arm in ('blocks','paired'):
        assert hits[arm]==raw['arms'][arm]['hits']
        assert hit_by_q[arm]==raw['arms'][arm]['native_Q_column_in_span']
    logs=[]
    for i,Q in enumerate(targets):
        ctrl=next(x for x in controls if x['p']==p and x['target_index']==i)
        assert point(ctrl['Q'])==Q
        k=ctrl['bsgs']['log']
        assert k==ctrl['rho32']['log'] and times(k,G,a,p)==Q
        logs.append(k)
    return {'p':p,'r':r,'group_order':order,'L':L,'N':N,
            'T':{arm:raw['arms'][arm]['T'] for arm in bases},
            'S':{arm:raw['arms'][arm]['S'] for arm in bases},
            'hits':hits,'control_logs':logs,'probes':len(probes),
            'wrong_scalar_rejects':rejected_mutations,
            'peak_rss_bytes':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*
                (1024 if sys.platform.startswith('linux') else 1)}


def main():
    select=(HERE/'selection.json').read_bytes()
    rows=json.loads(select)['selection']
    controls=json.loads((HERE/'controls.json').read_text())
    assert len(controls)==16
    candidates={}
    for phase in ('dev','holdout'):
        panel=json.loads((HERE/f'candidate-{phase}.json').read_text())
        assert panel['selection_sha256']==hashlib.sha256(select).hexdigest()
        for raw in panel['curves']:
            assert raw['p'] not in candidates
            candidates[raw['p']]=raw
    assert len(candidates)==4
    result=[verify_curve(row,candidates[row['p']],controls) for row in rows]
    out={'schema':'progression-block-independent-replay/v1',
         'audited_utc':datetime.now(timezone.utc).isoformat(),
         'selection_sha256':hashlib.sha256(select).hexdigest(),
         'curves':result}
    (HERE/'audit.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps([{'p':x['p'],'T':x['T'],'S':x['S'],'hits':x['hits'],
                       'probes':x['probes'],'wrong_scalar_rejects':x['wrong_scalar_rejects']}
                      for x in result]))


if __name__=='__main__':main()
