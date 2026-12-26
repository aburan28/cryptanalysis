#!/usr/bin/env python3
"""Cold exact 3+3 and two same-Q rho log-recovery controls."""
import json
import math
import resource
from pathlib import Path
import screen

HERE=Path(__file__).resolve().parent

def minus(P,F):return None if P is None else (P[0],F.sub(0,P[1]))

def exact_33(row,target):
    p,a,r,B=row['p'],row['a'],row['r'],2*row['N']
    G=tuple(row['G']);Q=tuple(target['point']);tid=target['index']
    F=screen.Fp(p)
    scalars,rejects=screen.base_scalars(p,r,0,B)
    base=[screen.mul(s,G,a,F) for s in scalars]
    triples={}
    def visit(start,depth,P,s):
        if depth==3:
            if P in triples:assert triples[P]==s
            else:triples[P]=s
            return
        for i in range(start,B):
            visit(i,depth+1,screen.add(P,base[i],a,F),(s+scalars[i])%r)
    visit(0,0,None,0)
    negatives=[(minus(P,F),s) for P,s in triples.items()]
    setup=dict(F.c);pair_tests=0
    u=screen.H(f'walk/{p}/{tid}',r)
    R=screen.add(Q,screen.mul(u,G,a,F),a,F)
    for step in range(1,r+1):
        for negT,s in negatives:
            pair_tests+=1
            need=screen.add(R,negT,a,F)
            if need in triples:
                k=(s+triples[need]-u)%r
                assert screen.mul(k,G,a,F)==Q
                return dict(log=k,source_steps=step,pair_tests=pair_tests,
                            triple_table_entries=len(triples),base_rejected=rejects,
                            setup_ops=setup,ops=dict(F.c),
                            peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        R=screen.add(R,G,a,F);u=(u+1)%r
    raise RuntimeError('exact 3+3 failed')

def rho32(row,target):
    p,a,r=row['p'],row['a'],row['r']
    G=tuple(row['G']);Q=tuple(target['point']);tid=target['index']
    F=screen.Fp(p);jumps=[];steps=0
    def canon(st):
        P,u,v=st
        if P is not None and P[1]>p//2:return minus(P,F),(-u)%r,(-v)%r
        return st
    def step(st):
        P,u,v=st;J,du,dv=jumps[(P[0] if P else 0)%32]
        return canon((screen.add(P,J,a,F),(u+du)%r,(v+dv)%r))
    for retry in range(128):
        jumps.clear()
        for j in range(32):
            du=screen.H(f'rho32/a/{p}/{tid}/{retry}/{j}',r)
            dv=screen.H(f'rho32/b/{p}/{tid}/{retry}/{j}',r)
            J=screen.add(screen.mul(du,G,a,F),screen.mul(dv,Q,a,F),a,F)
            jumps.append((J,du,dv))
        u=screen.H(f'rho32/start/a/{p}/{tid}/{retry}',r)
        v=screen.H(f'rho32/start/b/{p}/{tid}/{retry}',r)
        start=canon((screen.add(screen.mul(u,G,a,F),screen.mul(v,Q,a,F),a,F),u,v))
        tort=step(start);hare=step(step(start));steps+=3
        for _ in range(80*math.isqrt(r)+100):
            if tort[0]==hare[0]:
                den=(tort[2]-hare[2])%r
                if den:
                    k=(hare[1]-tort[1])*pow(den,-1,r)%r
                    if screen.mul(k,G,a,F)==Q:
                        return dict(log=k,retry=retry,walk_step_calls=steps,ops=dict(F.c),
                                    peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
                break
            tort=step(tort);hare=step(step(hare));steps+=3
    raise RuntimeError('rho32 failed')

def rho3(row,target):
    p,a,r=row['p'],row['a'],row['r']
    G=tuple(row['G']);Q=tuple(target['point']);tid=target['index']
    F=screen.Fp(p);GQ=screen.add(G,Q,a,F)
    jumps=((G,1,0),(Q,0,1),(GQ,1,1));steps=0
    def step(st):
        P,u,v=st;J,du,dv=jumps[(P[0] if P else 0)%3]
        return screen.add(P,J,a,F),(u+du)%r,(v+dv)%r
    for retry in range(128):
        u=screen.H(f'rho3/start/a/{p}/{tid}/{retry}',r)
        v=screen.H(f'rho3/start/b/{p}/{tid}/{retry}',r)
        start=screen.add(screen.mul(u,G,a,F),screen.mul(v,Q,a,F),a,F),u,v
        tort=step(start);hare=step(step(start));steps+=3
        for _ in range(80*math.isqrt(r)+100):
            if tort[0]==hare[0]:
                den=(tort[2]-hare[2])%r
                if den:
                    k=(hare[1]-tort[1])*pow(den,-1,r)%r
                    if screen.mul(k,G,a,F)==Q:
                        return dict(log=k,retry=retry,walk_step_calls=steps,ops=dict(F.c),
                                    peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
                break
            tort=step(tort);hare=step(step(hare));steps+=3
    raise RuntimeError('rho3 failed')

def main():
    rows=json.loads((HERE/'curve-selection.json').read_text())['chosen']
    out=[]
    for row in rows:
        for target in row['targets']:
            exact=exact_33(row,target)
            r32=rho32(row,target)
            r3=rho3(row,target)
            assert exact['log']==r32['log']==r3['log']
            result=dict(p=row['p'],r=row['r'],target_index=target['index'],
                        target=target['point'],exact_33=exact,rho32=r32,rho3=r3)
            out.append(result)
            print(json.dumps(dict(p=row['p'],target_index=target['index'],
                                  log=exact['log'],exact_steps=exact['source_steps'],
                                  rho32_steps=r32['walk_step_calls'],
                                  rho3_steps=r3['walk_step_calls'])),flush=True)
    (HERE/'controls.json').write_text(json.dumps(out,indent=2)+'\n')

if __name__=='__main__':main()
