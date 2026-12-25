#!/usr/bin/env python3
"""Frozen coordinate-character six-sum soundness and cost screen."""
import hashlib
import itertools
import json
import math
import resource
import subprocess
import sys
from collections import Counter
from pathlib import Path

HERE=Path(__file__).resolve().parent
FIELDS=(1429,5741,22961,91867)

def H(label,mod):
    return int.from_bytes(hashlib.sha256(label.encode()).digest(),'big')%mod

def fdb(n):
    raw=subprocess.check_output(['curl','-fsS','--max-time','30',f'https://factordb.com/api?query={n}'])
    return json.loads(raw)

class Fp:
    def __init__(self,p):self.p=p;self.c=Counter()
    def add(self,x,y):self.c['A']+=1;return (x+y)%self.p
    def sub(self,x,y):self.c['A']+=1;return (x-y)%self.p
    def mul(self,x,y):self.c['M']+=1;return x*y%self.p
    def sq(self,x):self.c['S']+=1;return x*x%self.p
    def inv(self,x):
        self.c['I']+=1
        if x%self.p==0:raise ZeroDivisionError
        return pow(x,-1,self.p)
    def div(self,x,y):return self.mul(x,self.inv(y))

def add(P,Q,a,F):
    if P is None:return Q
    if Q is None:return P
    x,y=P;u,v=Q
    if x==u and (y+v)%F.p==0:return None
    if P==Q:
        m=F.div(F.add(F.mul(3,F.sq(x)),a),F.mul(2,y))
    else:
        m=F.div(F.sub(v,y),F.sub(u,x))
    X=F.sub(F.sub(F.sq(m),x),u)
    return X,F.sub(F.mul(m,F.sub(x,X)),y)

def mul(k,P,a,F):
    R=None
    while k:
        if k&1:R=add(R,P,a,F)
        P=add(P,P,a,F);k>>=1
    return R

def roots_table(p,F=None):
    roots=[[] for _ in range(p)]
    for y in range(p):roots[(F.sq(y) if F else y*y%p)].append(y)
    return roots

def rhs(x,a,b,p):return (x*x*x+a*x+b)%p

def select():
    chosen=[];trail=[]
    for p in FIELDS:
        pf=fdb(p);assert pf['status']=='P'
        roots=roots_table(p)
        row=None
        for a,b in itertools.product(range(2,11),range(1,41)):
            if (4*a*a*a+27*b*b)%p==0:continue
            r=1+sum(len(roots[rhs(x,a,b,p)]) for x in range(p))
            ans=fdb(r)
            trail.append(dict(p=p,a=a,b=b,r=r,fid=ans['id'],status=ans['status']))
            if ans['status']=='P' and r not in (p,p+1):
                pts=[(x,y) for x in range(p) for y in roots[rhs(x,a,b,p)]]
                G=pts[0];N=next(n for n in range(1,r) if n**6>=r)
                targets=[];j=0
                while len(targets)<4:
                    x=H(f'target/{p}/{j}',p)
                    ys=roots[rhs(x,a,b,p)]
                    if ys:
                        targets.append(dict(index=j,point=(x,ys[H(f'target/sign/{p}/{j}',len(ys))])))
                    j+=1
                row=dict(p=p,a=a,b=b,r=r,N=N,G=G,targets=targets,
                         p_fid=pf['id'],r_fid=ans['id'],target_draws=j,
                         curve_order_x_tests=p,root_table_squares=p)
                break
        assert row is not None,p
        chosen.append(row)
        print(json.dumps({k:row[k] for k in ('p','a','b','r','N','G','targets')}),flush=True)
    (HERE/'curve-selection.json').write_text(json.dumps(dict(chosen=chosen,trail=trail),indent=2)+'\n')

def base_scalars(p,r,rep,B):
    out=[];used=set();j=0
    while len(out)<B:
        z=H(f'base/{p}/{rep}/{len(out)}/{j}',r);j+=1
        if z==0 or z in used or (-z)%r in used:continue
        out.append(z);used.add(z)
    return out,j-B

def arm(row,rep,B):
    p,a,b,r=(row[k] for k in ('p','a','b','r'))
    G=tuple(row['G']);Q=tuple(row['targets'][0]['point'])
    F=Fp(p);scalars,rejects=base_scalars(p,r,rep,B)
    base=[mul(z,G,a,F) for z in scalars]
    base_ops=Counter(F.c)
    table={};retained=set();checksums=Counter()
    counts=Counter({k:0 for k in ('canonical','ordered','six_distinct','infinity',
                                  'point_collisions','true_tuple_retained')})
    def visit(start,depth,P,s,c,path):
        if depth==6:
            counts['canonical']+=1
            multiplicity=math.factorial(6)
            for n in Counter(path).values():multiplicity//=math.factorial(n)
            counts['ordered']+=multiplicity
            if len(set(path))==6:counts['six_distinct']+=1
            if P is None:counts['infinity']+=1
            if P in table:
                counts['point_collisions']+=1
                assert table[P]==s
            else:table[P]=s
            checksums[c]+=1
            if P is not None and c==P[0]:
                counts['true_tuple_retained']+=1
                retained.add(P)
            return
        for i in range(start,B):
            PP=add(P,base[i],a,F)
            cc=base[i][0] if depth==0 else F.add(c,base[i][0])
            visit(i,depth+1,PP,(s+scalars[i])%r,cc,path+(i,))
    visit(0,0,None,0,0,())
    assert counts['ordered']==B**6
    setup_ops=Counter(F.c)
    # This complete x-fiber census diagnoses checksum false positives only;
    # it is excluded from candidate setup and has a separate p-square cost.
    roots=roots_table(p)
    checksum_point_pairs=sum(n*len(roots[rhs(c,a,b,p)]) for c,n in checksums.items())
    false_pairs=checksum_point_pairs-counts['true_tuple_retained']
    query_ops=Counter();exact_hits=0;filtered_hits=0
    for j in range(16):
        before=Counter(F.c)
        u=H(f'source/{p}/{rep}/{B}/{j}',r)
        R=add(Q,mul(u,G,a,F),a,F)
        if R in table:
            exact_hits+=1
            k=(table[R]-u)%r
            assert mul(k,G,a,F)==Q
        if R in retained:filtered_hits+=1
        query_ops.update(F.c-before)
    S=len(table);T=len(retained)
    return dict(p=p,a=a,b=b,r=r,rep=rep,B=B,N=row['N'],G=G,Q=Q,
        base_scalars=scalars,base_rejected=rejects,base_ops=dict(base_ops),
        setup_ops=dict(setup_ops),source_query_ops=dict(query_ops),source_tests=16,
        S=S,T=T,p_rel=S/r,p_retained=T/r,checksum_false_point_pairs=false_pairs,
        checksum_point_pairs=checksum_point_pairs,exact_source_hits=exact_hits,
        filtered_source_hits=filtered_hits,diagnostic_root_table_squares=p,
        peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,**counts)

def run(panel):
    rows=json.loads((HERE/'curve-selection.json').read_text())['chosen']
    selected=rows[:3] if panel=='dev' else rows[3:]
    output=[]
    for row in selected:
        for rep in range(8):
            for B in (row['N'],2*row['N']):
                result=arm(row,rep,B)
                output.append(result)
                print(json.dumps({k:result[k] for k in ('p','r','rep','B','canonical','S','T','true_tuple_retained','checksum_false_point_pairs')}),flush=True)
    (HERE/f'candidate-{panel}.json').write_text(json.dumps(output,indent=2)+'\n')

if __name__=='__main__':
    {'select':select,'dev':lambda:run('dev'),'holdout':lambda:run('holdout')}[sys.argv[1]]()
