#!/usr/bin/env python3
"""Independent three-partition cold Floyd rho for frozen coordinate-only Q."""
import json
import math
from pathlib import Path
import audit
import screen

HERE=Path(__file__).resolve().parent

def solve(row):
    p,a,r=row['p'],row['a'],row['r']
    G,Q=tuple(row['generator']),tuple(row['target'])
    F=screen.Fp(p)
    GQ=screen.add(G,Q,a,F)
    jumps=((G,1,0),(Q,0,1),(GQ,1,1))
    steps=0
    for retry in range(128):
        u=screen.H(f'classic-rho/start/a/{p}/{retry}',r)
        v=screen.H(f'classic-rho/start/b/{p}/{retry}',r)
        P=screen.add(screen.mul(u,G,a,F),screen.mul(v,Q,a,F),a,F)
        start=P,u,v
        def step(state):
            P,u,v=state
            J,du,dv=jumps[(P[0] if P else 0)%3]
            return screen.add(P,J,a,F),(u+du)%r,(v+dv)%r
        tort=step(start);hare=step(step(start));steps+=3
        for _ in range(80*math.isqrt(r)+100):
            if tort[0]==hare[0]:
                den=(tort[2]-hare[2])%r
                if den:
                    k=(hare[1]-tort[1])*pow(den,-1,r)%r
                    if audit.times(k,G,a,p)==Q:
                        assert screen.mul(k,G,a,F)==Q
                        return dict(p=p,r=r,log=k,retry=retry,walk_step_calls=steps,ops=dict(F.c))
                break
            tort=step(tort);hare=step(step(hare));steps+=3
    raise RuntimeError(f'classic rho failed: {p}')

def main():
    rows=json.loads((HERE/'candidate-dev.json').read_text())+json.loads((HERE/'candidate-holdout.json').read_text())
    result=[]
    for p in sorted({x['p'] for x in rows}):
        row=next(x for x in rows if x['p']==p)
        answer=solve(row)
        assert all(x['candidate_log']==answer['log'] for x in rows if x['p']==p)
        result.append(answer)
    (HERE/'rho-classic.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result))

if __name__=='__main__':main()
