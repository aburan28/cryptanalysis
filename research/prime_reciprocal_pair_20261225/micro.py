#!/usr/bin/env python3
"""Counted reciprocal-x paired six-summand relation microbenchmark."""
import argparse,hashlib,itertools,json,math,random,sys,tracemalloc
from collections import defaultdict
SEED=bytes.fromhex('33e55d282a15bf2f69b3505fd0ece8e6')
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


def K_size(r):
    K=2
    while K**6<4**6*r:K+=1
    return K

def generator(op,a,b):
    for x in range(op.p):
        y=op.sqrt(rhs(op,x,a,b))
        if y is not None and y!=0:return x,min(y,op.p-y)
    raise AssertionError('no generator')

def reciprocal_pairs(p,a,b,K):
    op=Ops(p);rng=stream('reciprocal',p);pairs=[];used=set();reject=defaultdict(int)
    def batch_inverses(xs):
        prefix=[1]
        for x in xs:prefix.append(op.M(prefix[-1],x))
        inv=op.I(prefix[-1]);out=[0]*len(xs)
        for i in range(len(xs)-1,-1,-1):
            out[i]=op.M(inv,prefix[i]);inv=op.M(inv,xs[i])
        return out
    while len(pairs)<K:
        xs=[rng.randrange(1,p) for _ in range(32)]
        for u,inv in zip(xs,batch_inverses(xs)):
            if len(pairs)==K:
                reject['unused_batched_inverse']+=1;continue
            v=op.M(2,inv)
            if u>=v:
                reject['noncanonical_or_fixed']+=1;continue
            if u in used or v in used:
                reject['repeated_x']+=1;continue
            yu=op.sqrt(rhs(op,u,a,b));yv=op.sqrt(rhs(op,v,a,b))
            if yu is None or yv is None or yu==0 or yv==0:
                reject['nonrational_or_torsion']+=1;continue
            pairs.append(((u,min(yu,p-yu)),(v,min(yv,p-yv))))
            used.update((u,v))
    return pairs,{'fp_ops':op.fp(),'counts':op.snap(),'rejects':dict(reject)}

def random_pairs(p,a,b,K):
    op=Ops(p);rng=stream('random-base',p);points=[];used=set();reject=defaultdict(int)
    while len(points)<2*K:
        x=rng.randrange(1,p)
        if x in used:reject['repeated_x']+=1;continue
        used.add(x);y=op.sqrt(rhs(op,x,a,b))
        if y is None or y==0:
            reject['nonrational_or_torsion']+=1;continue
        points.append((x,min(y,p-y)))
    return list(zip(points[::2],points[1::2])),{'fp_ops':op.fp(),'counts':op.snap(),'rejects':dict(reject)}

def build_atoms(p,a,pairs):
    op=Ops(p);atoms=[op.add(P,Q,a) for P,Q in pairs]
    return atoms,{'fp_ops':op.fp(),'counts':op.snap()}

def pair_table(p,a,atoms):
    op=Ops(p);table=defaultdict(list)
    for i,j in itertools.combinations(range(len(atoms)),2):
        table[op.add(atoms[i],atoms[j],a)].append((i,j))
    return table,{'fp_ops':op.fp(),'counts':op.snap(),'entries':sum(map(len,table.values())),
                  'unique_keys':len(table)}

def all_support(p,a,atoms,forbidden):
    op=Ops(p);support=set()
    for i,j,k in itertools.combinations(range(len(atoms)),3):
        Q=op.add(op.add(atoms[i],atoms[j],a),atoms[k],a)
        if Q not in forbidden:support.add(Q)
    return support,{'fp_ops_validation_only':op.fp(),'triples':math.comb(len(atoms),3)}

def make_targets(p,a,b,n,forbidden):
    op=Ops(p);rng=stream('target',p);seen=set();rows=[];reject=defaultdict(int);last=0
    while len(rows)<n:
        x=rng.randrange(p//2,p)
        if x in seen:reject['repeated_x']+=1;continue
        seen.add(x);y=op.sqrt(rhs(op,x,a,b))
        if y is None or y==0:reject['nonrational_or_torsion']+=1;continue
        Q=(x,min(y,p-y))
        if Q in forbidden:reject['in_base_or_generator']+=1;continue
        rows.append({'Q':Q,'selection_fp_ops':op.fp()-last});last=op.fp()
    return rows,{'fp_ops':op.fp(),'counts':op.snap(),'rejects':dict(reject)}

def query(p,a,Q,pairs,atoms,table):
    op=Ops(p);lookups=0;matches=0
    for k,H in enumerate(atoms):
        residual=op.add(Q,neg(H,p),a);lookups+=1
        for i,j in table.get(residual,()):
            matches+=1
            if k in (i,j):continue
            labels=tuple(sorted((i,j,k)));W=None
            for t in labels:
                for P in pairs[t]:W=op.add(W,P,a)
            if W!=Q:raise AssertionError('full-point witness mismatch')
            return labels,{'fp_ops':op.fp(),'counts':op.snap(),'lookups':lookups,
                           'label_matches':matches}
    return None,{'fp_ops':op.fp(),'counts':op.snap(),'lookups':lookups,
                 'label_matches':matches}

def retained_bytes(pairs,atoms,table):
    seen=set()
    def rec(obj):
        if id(obj) in seen:return 0
        seen.add(id(obj));v=sys.getsizeof(obj)
        if isinstance(obj,dict):v+=sum(rec(k)+rec(x) for k,x in obj.items())
        elif isinstance(obj,(tuple,list)):v+=sum(rec(x) for x in obj)
        return v
    return rec(pairs)+rec(atoms)+rec(table)

def arm(p,a,r,pairs,base_cost,qs,target_cost,forbidden):
    K=len(pairs);atoms,atom_cost=build_atoms(p,a,pairs)
    table,table_cost=pair_table(p,a,atoms)
    support,support_audit=all_support(p,a,atoms,forbidden)
    eligible=r-len(forbidden)
    p_rel=len(support)/eligible
    samples=[]
    for tr in qs:
        Q=tuple(tr['Q']);w,meta=query(p,a,Q,pairs,atoms,table)
        assert (w is not None)==(Q in support)
        samples.append({'Q':Q,'witness':w,'query':meta,
                        'selection_fp_ops':tr['selection_fp_ops']})
    setup=base_cost['fp_ops']+atom_cost['fp_ops']+table_cost['fp_ops']
    mean_query=sum(s['query']['fp_ops'] for s in samples)/len(samples)
    gate=setup+mean_query*K/p_rel if p_rel else None
    return {'K':K,'base':pairs,'base_cost':base_cost,'atoms':atoms,
            'atom_cost':atom_cost,'table_cost':table_cost,'support_audit':support_audit,
            'support_size':len(support),'eligible':eligible,'p_rel':p_rel,
            'p_rel_upper_bound':math.comb(K,3)/eligible,
            'N_relations_optimistic':K,'query_mean_fp_ops':mean_query,
            'setup_fp_ops':setup,'gate_fp_ops':gate,
            'retained_bytes':retained_bytes(pairs,atoms,table),'samples':samples}

def curve_run(c,n):
    p,a,b,r=(c[k] for k in ('p','a','b','r'))
    assert r!=p and (4*a*a*a+27*b*b)%p
    op=Ops(p);G=generator(op,a,b);assert op.scalar(G,r,a) is None
    K=K_size(r);rp,rc=reciprocal_pairs(p,a,b,K);cp,cc=random_pairs(p,a,b,K)
    forbidden={None,G}|{P for pair in rp+cp for P in pair}
    qs,tc=make_targets(p,a,b,n,forbidden)
    candidate=arm(p,a,r,rp,rc,qs,tc,forbidden)
    control=arm(p,a,r,cp,cc,qs,tc,forbidden)
    return {'p':p,'a':a,'b':b,'r':r,'G':G,'K':K,'n':n,
            'generator_fp_ops':op.fp(),'generator_counts':op.snap(),
            'targets':qs,'target_cost':tc,'forbidden_size':len(forbidden),
            'candidate':candidate,'control':control}

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--stage',choices=('dev','final'),required=True)
    ap.add_argument('--output',required=True);args=ap.parse_args()
    freeze=json.load(open(__file__.replace('micro.py','freeze.json')))
    curves=freeze['curves'][:2] if args.stage=='dev' else freeze['curves'][2:]
    n=32 if args.stage=='dev' else 64
    out={'schema':'prime-reciprocal-pair-micro/v1','stage':args.stage,
         'curves':[curve_run(c,n) for c in curves]}
    with open(args.output,'w') as f:json.dump(out,f,sort_keys=True,indent=2);f.write('\n')
    for c in out['curves']:
        print(c['r'],c['K'],c['candidate']['p_rel'],c['control']['p_rel'],
              c['candidate']['gate_fp_ops'],c['control']['gate_fp_ops'])

if __name__=='__main__':main()
