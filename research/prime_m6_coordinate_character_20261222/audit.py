#!/usr/bin/env python3
"""Independent arithmetic and full frozen-arm replay; no screen group law."""
import hashlib
import itertools
import json
import math
from collections import Counter
from pathlib import Path

HERE=Path(__file__).resolve().parent

def H(label,mod):return int.from_bytes(hashlib.sha256(label.encode()).digest(),'big')%mod

def neg(P,p):return None if P is None else (P[0],(-P[1])%p)

def plus(P,Q,a,p):
    if P is None:return Q
    if Q is None:return P
    x,y=P;u,v=Q
    if x==u and (y+v)%p==0:return None
    m=((3*x*x+a)*pow(2*y,-1,p) if P==Q else (v-y)*pow(u-x,-1,p))%p
    X=(m*m-x-u)%p
    return X,(m*(x-X)-y)%p

def times(k,P,a,p):
    R=None
    while k:
        if k&1:R=plus(R,P,a,p)
        P=plus(P,P,a,p);k>>=1
    return R

def group(row):
    p,a,b,r=row['p'],row['a'],row['b'],row['r'];G=tuple(row['G'])
    assert (G[1]*G[1]-G[0]**3-a*G[0]-b)%p==0
    out=[None]
    for _ in range(1,r):out.append(plus(out[-1],G,a,p))
    assert plus(out[-1],G,a,p) is None
    assert len(set(out))==r
    return out

def scalars(p,r,rep,B):
    out=[];used=set();j=0
    while len(out)<B:
        z=H(f'base/{p}/{rep}/{len(out)}/{j}',r);j+=1
        if not z or z in used or (-z)%r in used:continue
        out.append(z);used.add(z)
    return out,j-B

def replay_arm(row,arm,grp,xcount):
    p,r,B,rep=row['p'],row['r'],arm['B'],arm['rep']
    a,rejected=scalars(p,r,rep,B)
    assert a==arm['base_scalars'] and rejected==arm['base_rejected']
    base=[grp[s] for s in a]
    assert all(P is not None for P in base)
    table={};retained=set();checksums=Counter();counts=Counter()
    for I in itertools.combinations_with_replacement(range(B),6):
        s=sum(a[i] for i in I)%r;P=grp[s]
        c=sum(base[i][0] for i in I)%p
        counts['canonical']+=1
        m=math.factorial(6)
        for n in Counter(I).values():m//=math.factorial(n)
        counts['ordered']+=m
        counts['six_distinct']+=len(set(I))==6
        counts['infinity']+=P is None
        if P in table:
            counts['point_collisions']+=1
            assert table[P]==s
        else:table[P]=s
        checksums[c]+=1
        if P is not None and c==P[0]:
            counts['true_tuple_retained']+=1
            retained.add(P)
    assert counts['ordered']==B**6
    for key in ('canonical','ordered','six_distinct','infinity','point_collisions','true_tuple_retained'):
        assert counts[key]==arm[key],(p,rep,B,key,counts[key],arm[key])
    assert len(table)==arm['S'] and len(retained)==arm['T']
    assert arm['p_rel']==len(table)/r and arm['p_retained']==len(retained)/r
    pairs=sum(n*xcount[c] for c,n in checksums.items())
    assert pairs==arm['checksum_point_pairs']
    assert pairs-counts['true_tuple_retained']==arm['checksum_false_point_pairs']
    Q=tuple(row['targets'][0]['point']);exact=filtered=0
    for j in range(16):
        u=H(f'source/{p}/{rep}/{B}/{j}',r)
        R=plus(Q,grp[u],row['a'],p)
        if R in table:
            exact+=1
            assert grp[(table[R]-u)%r]==Q
        filtered+=R in retained
    assert exact==arm['exact_source_hits'] and filtered==arm['filtered_source_hits']
    return dict(p=p,r=r,rep=rep,B=B,canonical=counts['canonical'],S=len(table),
                T=len(retained),true_tuple_retained=counts['true_tuple_retained'],
                false_point_pairs=pairs-counts['true_tuple_retained'])

def replay_exact(row,target,control,grp):
    p,a,r,B=row['p'],row['a'],row['r'],2*row['N']
    scal,_=scalars(p,r,0,B)
    triple={}
    for I in itertools.combinations_with_replacement(range(B),3):
        s=sum(scal[i] for i in I)%r;P=grp[s]
        if P in triple:assert triple[P]==s
        else:triple[P]=s
    assert len(triple)==control['triple_table_entries']
    Q=tuple(target['point']);u=H(f'walk/{p}/{target["index"]}',r)
    pair_tests=0
    for step in range(1,r+1):
        R=plus(Q,grp[u],a,p)
        for P,s in triple.items():
            pair_tests+=1
            need=plus(R,neg(P,p),a,p)
            if need in triple:
                k=(s+triple[need]-u)%r
                assert k==control['log'] and grp[k]==Q
                assert step==control['source_steps'] and pair_tests==control['pair_tests']
                return
        u=(u+1)%r
    raise AssertionError('exact control did not recover')

def replay_rho(row,target,control,grp,variant):
    p,a,r=row['p'],row['a'],row['r'];G=tuple(row['G']);Q=tuple(target['point']);tid=target['index']
    calls=0
    for retry in range(control['retry']+1):
        if variant=='rho32':
            jumps=[]
            for j in range(32):
                du=H(f'rho32/a/{p}/{tid}/{retry}/{j}',r)
                dv=H(f'rho32/b/{p}/{tid}/{retry}/{j}',r)
                jumps.append((plus(grp[du],times(dv,Q,a,p),a,p),du,dv))
            u=H(f'rho32/start/a/{p}/{tid}/{retry}',r)
            v=H(f'rho32/start/b/{p}/{tid}/{retry}',r)
            def canon(st):
                P,x,y=st
                return (neg(P,p),(-x)%r,(-y)%r) if P is not None and P[1]>p//2 else st
            start=canon((plus(grp[u],times(v,Q,a,p),a,p),u,v))
            def step(st):
                P,x,y=st;J,du,dv=jumps[(P[0] if P else 0)%32]
                return canon((plus(P,J,a,p),(x+du)%r,(y+dv)%r))
        else:
            jumps=((G,1,0),(Q,0,1),(plus(G,Q,a,p),1,1))
            u=H(f'rho3/start/a/{p}/{tid}/{retry}',r)
            v=H(f'rho3/start/b/{p}/{tid}/{retry}',r)
            start=plus(grp[u],times(v,Q,a,p),a,p),u,v
            def step(st):
                P,x,y=st;J,du,dv=jumps[(P[0] if P else 0)%3]
                return plus(P,J,a,p),(x+du)%r,(y+dv)%r
        tort=step(start);hare=step(step(start));calls+=3
        for _ in range(80*math.isqrt(r)+100):
            if tort[0]==hare[0]:
                den=(tort[2]-hare[2])%r
                if den:
                    k=(hare[1]-tort[1])*pow(den,-1,r)%r
                    if grp[k]==Q:
                        assert retry==control['retry'] and calls==control['walk_step_calls']
                        assert k==control['log']
                        return
                break
            tort=step(tort);hare=step(step(hare));calls+=3
    raise AssertionError(f'{variant} did not replay')

def main():
    for label in ('dev','holdout'):
        raw=(HERE/f'candidate-{label}.json').read_bytes()
        pin=json.loads((HERE/f'candidate-{label}-freeze.json').read_text())
        assert hashlib.sha256(raw).hexdigest()==pin['output_sha256']
    raw=(HERE/'controls.json').read_bytes()
    pin=json.loads((HERE/'controls-freeze.json').read_text())
    assert hashlib.sha256(raw).hexdigest()==pin['controls_sha256']
    rows=json.loads((HERE/'curve-selection.json').read_text())['chosen']
    arms=json.loads((HERE/'candidate-dev.json').read_text())+json.loads((HERE/'candidate-holdout.json').read_text())
    controls=json.loads((HERE/'controls.json').read_text())
    result=[]
    for row in rows:
        p,a,b,r=row['p'],row['a'],row['b'],row['r']
        grp=group(row)
        xcount=Counter(P[0] for P in grp if P is not None)
        assert all(n==2 for n in xcount.values())
        witness=next(P for P in grp if P is not None and P[0]!=0)
        assert witness[0]==neg(witness,p)[0] and 2*witness[0]%p!=0
        for arm in (x for x in arms if x['p']==p):result.append(replay_arm(row,arm,grp,xcount))
        for target in row['targets']:
            Q=tuple(target['point']);assert Q in grp
            record=next(x for x in controls if x['p']==p and x['target_index']==target['index'])
            replay_exact(row,target,record['exact_33'],grp)
            for name in ('rho32','rho3'):
                replay_rho(row,target,record[name],grp,name)
                assert grp[record[name]['log']]==Q
    assert len(result)==64 and len(controls)==16
    # Directed sign, identity, doubling, all-equal and wrong-log controls.
    row=rows[0];p,a,r=row['p'],row['a'],row['r'];G=tuple(row['G'])
    assert plus(G,neg(G,p),a,p) is None
    assert plus(G,None,a,p)==G
    assert plus(G,G,a,p)==times(2,G,a,p)
    scal,_=scalars(p,r,0,row['N'])
    six=None
    for _ in range(6):six=plus(six,times(scal[0],G,a,p),a,p)
    assert six==times(6*scal[0]%r,G,a,p)
    Q=tuple(row['targets'][0]['point']);k=next(x['exact_33']['log'] for x in controls if x['p']==p)
    assert times((k+1)%r,G,a,p)!=Q and times((-k)%r,G,a,p)!=Q
    T=(0,0)
    assert (T[1]*T[1]-T[0]**3-T[0])%17==0
    assert neg(T,17)==T and plus(T,T,1,17) is None
    exceptions=dict(opposite_to_infinity=True,identity=True,doubling=True,
        all_equal_six=True,wrong_log=True,wrong_sign=True,
        x_multimap_opposites=True,two_torsion_fixed_sign=True,
        two_torsion_field_fid=17,two_torsion_field_status='P')
    (HERE/'audit.json').write_text(json.dumps(result,indent=2)+'\n')
    (HERE/'exceptions.json').write_text(json.dumps(exceptions,indent=2)+'\n')
    print(json.dumps(dict(arms=len(result),targets=len(controls),all_replayed=True)))

if __name__=='__main__':main()
