#!/usr/bin/env python3
"""Counted scalar-radix six-summand microbenchmark."""
import argparse,hashlib,itertools,json,math,random,sys,tracemalloc
from collections import defaultdict
SEED=bytes.fromhex('b658d8cedf4736b0a1822f606878baec')
def seed(label):return int.from_bytes(hashlib.sha256(SEED+b'|'+label.encode()).digest(),'big')
def stream(domain,p):return random.Random(int.from_bytes(hashlib.sha256(SEED+b'|'+domain.encode()+b'|'+str(p).encode()).digest(),'big'))
def neg(P,p):return None if P is None else (P[0],-P[1]%p)

class Ops:
    def __init__(self,p):self.p=p;self.c=defaultdict(int)
    def A(self,x,y):self.c['A']+=1;return (x+y)%self.p
    def D(self,x,y):self.c['A']+=1;return (x-y)%self.p
    def M(self,x,y):self.c['M']+=1;return x*y%self.p
    def S(self,x):self.c['S']+=1;return x*x%self.p
    def P(self,x,e):
        z=1
        while e:
            if e&1:z=self.M(z,x)
            e>>=1
            if e:x=self.S(x)
        return z
    def I(self,x):
        assert x%self.p;self.c['I']+=1
        return self.P(x,self.p-2)
    def sqrt(self,x):
        self.c['root_calls']+=1
        if x==0:return 0
        if self.P(x,(self.p-1)//2)!=1:return None
        if self.p%4==3:y=self.P(x,(self.p+1)//4)
        else:
            q=self.p-1;s=0
            while q%2==0:q//=2;s+=1
            z=2
            while self.P(z,(self.p-1)//2)!=self.p-1:z+=1
            c=self.P(z,q);t=self.P(x,q);y=self.P(x,(q+1)//2);m=s
            while t!=1:
                i=1;v=self.S(t)
                while v!=1:v=self.S(v);i+=1
                assert i<m
                d=self.P(c,1<<(m-i-1))
                y=self.M(y,d);c=self.S(d);t=self.M(t,c);m=i
                self.c['root_iterations']+=1
        assert self.S(y)==x
        return y
    def add(self,P,Q,a):
        self.c['point_add_calls']+=1
        if P is None:return Q
        if Q is None:return P
        u,v=P;x,y=Q;self.c['comparisons']+=1
        if u==x:
            self.c['comparisons']+=1
            if self.A(v,y)==0:return None
            lam=self.M(self.A(self.M(3,self.S(u)),a),self.I(self.A(v,v)))
        else:lam=self.M(self.D(y,v),self.I(self.D(x,u)))
        z=self.D(self.D(self.S(lam),u),x)
        return z,self.D(self.M(lam,self.D(u,z)),v)
    def scalar(self,P,k,a):
        R=None
        while k:
            if k&1:R=self.add(R,P,a)
            P=self.add(P,P,a);k>>=1
        return R
    def fp(self):return sum(self.c[k] for k in ('A','M','S'))
    def snap(self):return dict(self.c)

def rhs(op,x,a,b):return op.A(op.A(op.M(op.S(x),x),op.M(a,x)),b)

def order(p,a,b):
    sq=[0]*p
    for y in range(p):sq[y*y%p]+=1
    return 1+sum(sq[(x*x*x+a*x+b)%p] for x in range(p))


def generator(op,a,b):
    for x in range(op.p):
        y=op.sqrt(rhs(op,x,a,b))
        if y is not None and y!=0:return (x,min(y,op.p-y))
    raise AssertionError('no generator')

def make_targets(p,a,b,n,G):
    rng=stream('target',p);op=Ops(p);seen=set();rows=[];rejected=0;last=0
    while len(rows)<n:
        x=rng.randrange(p//2,p)
        if x in seen:
            rejected+=1;continue
        seen.add(x);y=op.sqrt(rhs(op,x,a,b))
        if y is None or y==0:
            rejected+=1;continue
        Q=(x,min(y,p-y))
        if Q==G:
            rejected+=1;continue
        rows.append({'Q':Q,'selection_fp_ops':op.fp()-last});last=op.fp()
    return rows,{'counts':op.snap(),'field_ops':op.fp(),'rejected':rejected}

def radix_base(op,G,a,B,r):
    blocks=[];step=G;used=set();offsets=[];offset_tests=0
    for j in range(6):
        if j:step=op.scalar(step,B,a)
        stride=B**j
        for offset in range(1,r):
            offset_tests+=1
            labels=[(offset+digit*stride)%r for digit in range(B)]
            if 0 not in labels and len(set(labels))==B and not used.intersection(labels):break
        else:raise AssertionError('no disjoint radix block offset')
        used.update(labels);offsets.append(offset)
        row=[];P=op.scalar(G,offset,a)
        for digit in range(B):
            row.append(P);P=op.add(P,step,a)
        blocks.append(row)
    assert len(used)==6*B
    return blocks,offsets,offset_tests

def table_build(op,G,a,B):
    table={};P=None
    for s in range(B**3):
        assert P not in table
        table[P]=s
        P=op.add(P,G,a)
    H=P
    return table,H

def retained_bytes(blocks,table):
    # Recursive container estimate; Python VM allocator/RSS is reported separately.
    seen=set()
    def size(x):
        if id(x) in seen:return 0
        seen.add(id(x));v=sys.getsizeof(x)
        if isinstance(x,dict):v+=sum(size(k)+size(y) for k,y in x.items())
        elif isinstance(x,(list,tuple)):v+=sum(size(y) for y in x)
        return v
    return size(blocks)+size(table)

def query(op,G,Q,H,shift,shift_scalar,a,r,B,table):
    residual=op.add(Q,neg(shift,op.p),a);lookups=0;rejected=0
    for k in range((r+B**3-1)//B**3):
        lookups+=1;s=table.get(residual)
        if s is not None:
            dprime=s+k*B**3
            if dprime<r:
                d=(dprime+shift_scalar)%r
                if op.scalar(G,d,a)==Q:
                    return d,{'lookups':lookups,'rejected':rejected,'counts':op.snap(),'fp_ops':op.fp()}
            rejected+=1
        if k+1<(r+B**3-1)//B**3:residual=op.add(residual,neg(H,op.p),a)
    raise AssertionError('six-digit coverage failed')

def curve_run(c,n):
    p,a,b,r=(c[k] for k in ('p','a','b','r'))
    assert r!=p and (4*a*a*a+27*b*b)%p
    genop=Ops(p);G=generator(genop,a,b)
    assert genop.scalar(G,r,a) is None
    target_rows,target_meta=make_targets(p,a,b,n,G)
    B=2
    while B**6<r:B+=1
    baseop=Ops(p);blocks,offsets,offset_tests=radix_base(baseop,G,a,B,r)
    tableop=Ops(p);table,H=table_build(tableop,G,a,B)
    shift_scalar=sum(offsets)%r;shift=tableop.scalar(G,shift_scalar,a)
    assert len(table)==B**3 and table[None]==0
    assert H==tableop.scalar(G,B**3,a)
    samples=[]
    for tr in target_rows:
        Q=tuple(tr['Q']);op=Ops(p)
        d,meta=query(op,G,Q,H,shift,shift_scalar,a,r,B,table)
        samples.append({'Q':Q,'log':d,'query':meta,'selection_fp_ops':tr['selection_fp_ops']})
    setup=genop.fp()+baseop.fp()+tableop.fp()
    trials=sum(s['query']['lookups'] for s in samples)
    query_fp=sum(s['query']['fp_ops'] for s in samples)
    p_rel=B**3/r
    mean_probe=query_fp/trials
    gate=setup+mean_probe/p_rel+target_meta['field_ops']/n
    expected_probes=sum((d//B**3)+1 for d in range(r))/r
    memory=retained_bytes(blocks,table)
    return {'p':p,'a':a,'b':b,'r':r,'G':G,'B':B,'n':n,
            'base_points':len(blocks)*B,'block_offsets':offsets,
            'offset_candidates':offset_tests,
            'shift_scalar':shift_scalar,'table_size':len(table),
            'p_rel_exact_uniform':p_rel,'p_rel_empirical_stopped':n/trials,
            'mean_fp_per_probe':mean_probe,'expected_probes_exact_uniform':expected_probes,
            'optimistic_gate_fp':gate,'setup_fp_ops':setup,'query_fp_ops':query_fp,
            'mean_cold_fp_ops':setup+(query_fp+target_meta['field_ops'])/n,'retained_bytes':memory,
            'generator':{'fp_ops':genop.fp(),'counts':genop.snap()},
            'targets':target_meta,'base':{'fp_ops':baseop.fp(),'counts':baseop.snap()},
            'table':{'fp_ops':tableop.fp(),'counts':tableop.snap()},
            'samples':samples}

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--stage',choices=('dev','final'),required=True)
    ap.add_argument('--output',required=True);args=ap.parse_args()
    freeze=json.load(open(__file__.replace('micro.py','freeze.json')))
    curves=freeze['curves'][:2] if args.stage=='dev' else freeze['curves'][2:]
    n=16 if args.stage=='dev' else 32
    out={'schema':'prime-radix-six-micro/v1','stage':args.stage,'curves':[curve_run(c,n) for c in curves]}
    with open(args.output,'w') as f:json.dump(out,f,sort_keys=True,indent=2);f.write('\n')
    for c in out['curves']:
        print(c['r'],c['B'],c['p_rel_exact_uniform'],c['mean_fp_per_probe'],c['mean_cold_fp_ops'])

if __name__=='__main__':main()
