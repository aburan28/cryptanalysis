#!/usr/bin/env python3
"""Frozen toy conic residual cost/yield screen; no ECDLP candidate solver."""
import hashlib
import itertools
import json
import math
import resource
import subprocess
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
PS = (1019, 4079, 16381)
TRIALS = (5000, 10000, 20000)


def hashint(label, mod):
    return int.from_bytes(hashlib.sha256(label.encode()).digest(), 'big') % mod


def fdb(n):
    return json.loads(subprocess.check_output(['curl', '-fsS', '--max-time', '30',
                                                'https://factordb.com/api?query=' + str(n)]))


def roots_table(p, F=None):
    roots = [[] for _ in range(p)]
    for y in range(p):
        roots[(F.mul(y,y) if F else y*y % p)].append(y)
    return roots


def points(p, a, b, roots, F=None):
    def fx(x):
        return F.add(F.add(F.mul(x,F.mul(x,x)),F.mul(a,x)),b) if F else (x*x*x+a*x+b)%p
    return [(x, y) for x in range(p) for y in roots[fx(x)]]


def select():
    rows = []
    chosen = []
    for p in PS:
        pf = fdb(p)
        assert pf['status'] == 'P'
        roots = roots_table(p)
        found = None
        for a, b in itertools.product(range(1, 41), repeat=2):
            if (4*a*a*a+27*b*b) % p == 0:
                continue
            r = 1 + sum(len(roots[(x*x*x+a*x+b) % p]) for x in range(p))
            answer = fdb(r)  # FactorDB precedes any primality decision.
            rows.append(dict(p=p, a=a, b=b, r=r, fid=answer['id'], status=answer['status']))
            if answer['status'] == 'P' and r != p and r != p+1:
                found = dict(p=p, a=a, b=b, r=r, p_fid=pf['id'], r_fid=answer['id'])
                break
        assert found, p
        chosen.append(found)
    (HERE/'curve-selection.json').write_text(json.dumps(dict(chosen=chosen, trail=rows), indent=2)+'\n')
    print(json.dumps(chosen))


class Field:
    def __init__(self, p):
        self.p = p
        self.c = Counter()

    def add(self, x, y):
        self.c['A'] += 1
        return (x+y) % self.p

    def sub(self, x, y):
        self.c['A'] += 1
        return (x-y) % self.p

    def mul(self, x, y):
        self.c['M'] += 1
        return x*y % self.p

    def inv(self, x):
        self.c['I'] += 1
        if x % self.p == 0:
            raise ZeroDivisionError
        return pow(x, -1, self.p)

    def div(self, x, y):
        return self.mul(x, self.inv(y))


def add(P, Q, a, F):
    if P is None:
        return Q
    if Q is None:
        return P
    x, y = P
    u, v = Q
    if x == u and (y+v) % F.p == 0:
        return None
    if P == Q:
        slope = F.div(F.add(F.mul(3, F.mul(x, x)), a), F.mul(2, y))
    else:
        slope = F.div(F.sub(v, y), F.sub(u, x))
    z = F.sub(F.sub(F.mul(slope, slope), x), u)
    w = F.sub(F.mul(slope, F.sub(x, z)), y)
    return z, w


def mul(k, P, a, F):
    R = None
    while k:
        if k & 1:
            R = add(R, P, a, F)
        P = add(P, P, a, F)
        k >>= 1
    return R


def pmul(A, B, F):
    C = [0]*(len(A)+len(B)-1)
    for i, x in enumerate(A):
        for j, y in enumerate(B):
            C[i+j] = F.add(C[i+j], F.mul(x, y))
    return C


def synthetic(C, x, F):
    D = [0]*(len(C)-1)
    carry = C[-1]
    for i in range(len(C)-2, -1, -1):
        D[i] = carry
        carry = F.add(C[i], F.mul(x, carry))
    if carry:
        raise ValueError('nonroot')
    while len(D)>1 and D[-1]==0:
        D.pop()
    return D


def conic_residual(pts, a, b, F, roots):
    if any(P is None for P in pts):
        return None, 'infinity'
    if len(set(pts)) != 5:
        return None, 'coincident'
    if len({x for x, _ in pts}) != 5:
        return None, 'repeated_x'
    M = [[F.mul(x,x), F.mul(x,y), F.mul(y,y), x, y, 1] for x,y in pts]
    pivots = []
    for col in range(6):
        row = next((k for k in range(len(pivots),5) if M[k][col]), None)
        if row is None:
            continue
        i = len(pivots)
        M[i], M[row] = M[row], M[i]
        z = F.inv(M[i][col])
        M[i] = [F.mul(v,z) for v in M[i]]
        for k in range(5):
            if k != i and M[k][col]:
                z = M[k][col]
                M[k] = [F.sub(M[k][j],F.mul(z,M[i][j])) for j in range(6)]
        pivots.append(col)
        if len(pivots)==5:
            break
    if len(pivots)<5:
        return None, 'rank_drop'
    free = next(j for j in range(6) if j not in pivots)
    c = [0]*6
    c[free]=1
    for i,j in enumerate(pivots):
        c[j]=F.sub(0,M[i][free])
    u,v,w,s,t,z = c
    A = [F.add(F.mul(w,b),z), F.add(F.mul(w,a),s), u, w]
    B = [t,v]
    aa = pmul(A,A,F)
    bb = pmul(pmul(B,B,F),[b,a,0,1],F)
    C = [F.sub(aa[i] if i<len(aa) else 0,bb[i] if i<len(bb) else 0) for i in range(max(len(aa),len(bb)))]
    while len(C)>1 and C[-1]==0:
        C.pop()
    try:
        for x,_ in pts:
            C=synthetic(C,x,F)
    except ValueError:
        return None, 'eliminant_nonroot'
    if len(C)!=2 or C[1]==0:
        return None, 'degree_drop'
    x=F.div(F.sub(0,C[0]),C[1])
    den=F.add(t,F.mul(v,x))
    if den==0:
        return None, 'sign_ambiguous'
    y=F.div(F.sub(0,F.add(F.add(F.add(F.mul(w,F.add(F.add(F.mul(x,F.mul(x,x)),F.mul(a,x)),b)),F.mul(u,F.mul(x,x))),F.mul(s,x)),z)),den)
    R=(x,y)
    if y not in roots[(x*x*x+a*x+b)%F.p]:
        return None, 'wrong_sign_or_map'
    S=None
    for P in pts+[R]:
        S=add(S,P,a,F)
    if S is not None:
        return None, 'group_identity_fail'
    return R, 'ok'


def rho(G,Q,a,r,F):
    def canon(state):
        P,u,v=state
        if P is not None and P[1]>F.p//2:
            return (P[0],(-P[1])%F.p),(-u)%r,(-v)%r
        return state
    jumps=[]
    def step(state):
        P,u,v=state
        slot=(P[0] if P else 0)%len(jumps)
        J,du,dv=jumps[slot]
        return canon((add(P,J,a,F),(u+du)%r,(v+dv)%r))
    for retry in range(32):
        jumps.clear()
        for j in range(16):
            du=hashint(f'rho/jump/a/{F.p}/{retry}/{j}',r)
            dv=hashint(f'rho/jump/b/{F.p}/{retry}/{j}',r)
            J=add(mul(du,G,a,F),mul(dv,Q,a,F),a,F)
            jumps.append((J,du,dv))
        u=hashint(f'rho/a/{F.p}/{retry}',r)
        v=hashint(f'rho/b/{F.p}/{retry}',r)
        start=canon((add(mul(u,G,a,F),mul(v,Q,a,F),a,F),u,v))
        tort=step(start); hare=step(step(start))
        for _ in range(30*math.isqrt(r)+100):
            if tort[0]==hare[0]:
                den=(tort[2]-hare[2])%r
                if den:
                    k=(hare[1]-tort[1])*pow(den,-1,r)%r
                    if mul(k,G,a,F)==Q:
                        return k,retry
                break
            tort=step(tort);hare=step(step(hare))
    raise RuntimeError('rho failed')


def run():
    chosen=json.loads((HERE/'curve-selection.json').read_text())['chosen']
    output=[]
    for idx,row in enumerate(chosen):
        p,a,b,r=(row[k] for k in ('p','a','b','r'))
        F=Field(p)
        roots=roots_table(p,F)
        pts=points(p,a,b,roots,F)
        assert len(pts)+1==r
        B=next(n for n in range(1,r) if n**6>=r)
        base=[]; seen_x=set()
        for P in pts:
            if P[0] not in seen_x:
                base.append(P);seen_x.add(P[0])
            if len(base)==B:
                break
        base_set=set(base);G=pts[0]
        offset=0
        while True:
            x=hashint(f'target/{p}/{offset}',p)
            ys=roots[(x*x*x+a*x+b)%p]
            if ys:
                Q=(x,ys[hashint(f'target/sign/{p}/{offset}',len(ys))])
                if Q not in base_set:
                    break
            offset+=1
        setup=Counter(F.c); outcomes=Counter(); trial_ops=Counter(); successes=0
        for i in range(TRIALS[idx]):
            before=Counter(F.c)
            u=hashint(f'source/{p}/{i}',r)
            T=add(Q,mul(u,G,a,F),a,F)
            ids=sorted(range(B),key=lambda j:hashint(f'tuple/{p}/{i}/{j}',1<<256))[:4]
            four=[base[j] for j in ids]
            R,status=conic_residual([T]+four,a,b,F,roots)
            outcomes[status]+=1
            if status=='ok' and R in base_set:
                successes+=1
            trial_ops.update(F.c-before)
        candidate_counts=Counter(F.c)
        rhoF=Field(p)
        k,retry=rho(G,Q,a,r,rhoF)
        directed={}
        for name,arr in (('infinity',[None]+base[:4]),('all_equal',[base[0]]*5),('repeated_x',[base[0],(base[0][0],(-base[0][1])%p)]+base[1:4]),('coincident',[base[0]]*2+base[1:4])):
            _,directed[name]=conic_residual(arr,a,b,Field(p),roots)
        output.append(dict(**row,B=B,trial_count=TRIALS[idx],target=Q,target_offset=offset,generator=G,setup=dict(setup),trial_ops=dict(trial_ops),outcomes=dict(outcomes),successes=successes,exact_p_rel=f'{B}/{r}',rho_log=k,rho_retry=retry,rho_ops=dict(rhoF.c),candidate_total=dict(candidate_counts),peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,directed=directed))
    (HERE/'raw.json').write_text(json.dumps(output,indent=2)+'\n')
    print(json.dumps([{k:v for k,v in row.items() if k in ('p','r','B','successes','outcomes','rho_log')} for row in output]))


if __name__=='__main__':
    {'select':select,'run':run}[sys.argv[1]]()
