#!/usr/bin/env python3
"""Counted subgroup-x factor base and compressed triple-sum relation microbench."""
import argparse,hashlib,itertools,json,math,random,sys,tracemalloc
from collections import defaultdict
PREFIX='multsubgroup-triples-v1|20261225|'
def seed(label):return int(hashlib.sha256((PREFIX+label).encode()).hexdigest(),16)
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

FACTORS={
    4099:((2,1),(3,1),(683,1)),
    5003:((2,1),(41,1),(61,1)),
    40009:((2,3),(3,1),(1667,1)),
    65519:((2,1),(17,1),(41,1),(47,1)),
    131071:((2,1),(3,1),(5,1),(17,1),(257,1)),
}
DEV=((4099,2231,777,4073),(5003,3239,581,5011))
FINAL=((40009,1424,25718,40111),(65519,2776,11967,65831),
       (131071,57600,14428,131009))

def base_size(r):
    b=6
    while (5*b)**6<(14**6)*r:b+=1
    return b

def divisors(factors):
    out=[1]
    for q,e in factors:
        out=[d*q**j for d in out for j in range(e+1)]
    return sorted(out)

def primitive_root(op,p,factors):
    for g in range(2,p):
        if all(op.P(g,(p-1)//q)!=1 for q,_ in factors):return g
    raise AssertionError('no primitive root')

def pick_sign(y,p,label):
    y=min(y,p-y)
    return -y%p if seed(label)&1 else y

def subgroup_base(p,a,b,r):
    B=base_size(r);cap=8*B;op=Ops(p)
    candidates=[d for d in divisors(FACTORS[p]) if B<=d<=cap]
    if not candidates:
        return None,{'field_ops':0,'counts':{},'candidate_orders':[],
                     'order_cap':cap,'reason':'no divisor in B..8B'}
    g=primitive_root(op,p,FACTORS[p]);rejected=examined=0
    for d in candidates:
        h=op.P(g,(p-1)//d);x=1;base=[]
        for j in range(d):
            y=op.sqrt(rhs(op,x,a,b));examined+=1
            if y is not None and y!=0:
                base.append((x,pick_sign(y,p,f'sub|{p}|{d}|{x}')))
                if len(base)==B:
                    return base,{'field_ops':op.fp(),'counts':op.snap(),
                        'candidate_orders':candidates,'selected_order':d,
                        'generator':g,'order_cap':cap,'examined_x':examined,
                        'rejected_x':rejected,'mask_density':B/d}
            else:rejected+=1
            x=op.M(x,h)
    return None,{'field_ops':op.fp(),'counts':op.snap(),
                 'candidate_orders':candidates,'order_cap':cap,
                 'examined_x':examined,'rejected_x':rejected,
                 'reason':'not enough rational abscissae'}

def coordinate_base(p,a,b,r):
    B=base_size(r);op=Ops(p);rng=random.Random(seed(f'control-base|{p}'))
    base=[];seen=set();rejected=0
    while len(base)<B:
        x=rng.randrange(p)
        if x in seen:rejected+=1;continue
        seen.add(x);y=op.sqrt(rhs(op,x,a,b))
        if y is None or y==0:rejected+=1;continue
        base.append((x,pick_sign(y,p,f'control|{p}|{x}')))
    return base,{'field_ops':op.fp(),'counts':op.snap(),
                 'examined_x':len(seen),'rejected_x':rejected}

def triples(p,a,base):
    op=Ops(p);pair={}
    for i,j in itertools.combinations(range(len(base)),2):
        pair[i,j]=op.add(base[i],base[j],a)
    table=defaultdict(list);n=0
    for i,j,k in itertools.combinations(range(len(base)),3):
        T=op.add(pair[i,j],base[k],a)
        table[T].append((i,j,k));n+=1
    retained=sys.getsizeof(base)+sum(sys.getsizeof(P) for P in base)
    retained+=sys.getsizeof(pair)+sum(sys.getsizeof(key)+sys.getsizeof(v)
                                    for key,v in pair.items())
    retained+=sys.getsizeof(table)+sum(sys.getsizeof(key)+sys.getsizeof(v)+
        sum(sys.getsizeof(I) for I in v) for key,v in table.items())
    return table,{'field_ops':op.fp(),'counts':op.snap(),
        'labels':n,'unique_points':len(table),'retained_bytes':retained}

def target(p,a,b,label,forbidden):
    op=Ops(p);rng=random.Random(seed(label));rejected=0
    while True:
        x=rng.randrange(p);y=op.sqrt(rhs(op,x,a,b))
        if y is None or y==0:rejected+=1;continue
        Q=(x,y if rng.randrange(2)==0 else -y%p)
        if Q in forbidden:rejected+=1;continue
        return Q,{'field_ops':op.fp(),'counts':op.snap(),
                  'rejected_x_or_point':rejected}

def exact_support(p,a,base,forbidden):
    # Exhaustive measurement oracle only; never passed to the relation finder.
    op=Ops(p);seen=set()
    for I in itertools.combinations(range(len(base)),6):
        Q=None
        for i in I:Q=op.add(Q,base[i],a)
        if Q not in forbidden:seen.add(Q)
    return seen

def query(p,a,Q,base,table):
    op=Ops(p);lookups=labels=0
    for T,lefts in table.items():
        U=op.add(Q,neg(T,p),a);lookups+=1
        for J in table.get(U,()):
            for I in lefts:
                labels+=1
                W=tuple(sorted(I+J))
                if len(set(W))!=6:continue
                V=None
                for k in W:V=op.add(V,base[k],a)
                assert V==Q
                return W,{'field_ops':op.fp(),'counts':op.snap(),
                          'unique_probes':lookups,'label_checks':labels}
    return None,{'field_ops':op.fp(),'counts':op.snap(),
                 'unique_probes':lookups,'label_checks':labels}

def arm(p,a,r,base,base_cost,qs,targets_cost,forbidden):
    if base is None:
        return {'available':False,'base_cost':base_cost,'p_rel':0,
                'cost_per_trial':None,'gate_total':None,'reason':base_cost['reason']}
    table,build=triples(p,a,base);support=exact_support(p,a,base,forbidden)
    eligible=r-1-len(forbidden-{None});p_rel=len(support)/eligible
    assert p_rel<=math.comb(len(base),6)/eligible
    samples=[]
    for Q,qcost in zip(qs,targets_cost):
        witness,meta=query(p,a,Q,base,table)
        assert (witness is not None)==(Q in support)
        samples.append({'Q':Q,'witness':witness,'hit':witness is not None,
                        'query':meta,'target_cost':qcost,
                        'trial_field_ops':meta['field_ops']+qcost['field_ops']})
    mean=sum(s['trial_field_ops'] for s in samples)/len(samples)
    setup=base_cost['field_ops']+build['field_ops']
    gate=setup+mean*len(base)/p_rel if p_rel else None
    return {'available':True,'base':base,'base_cost':base_cost,
            'triple_build':build,'eligible':eligible,'support_size':len(support),
            'p_rel':p_rel,'N_relations_optimistic':len(base),
            'cost_per_trial':mean,'setup_field_ops':setup,'gate_total':gate,
            'samples':samples}

def one_curve(p,a,b,r,n):
    assert (4*a*a*a+27*b*b)%p and r!=p and order(p,a,b)==r
    sub,subcost=subgroup_base(p,a,b,r)
    random_base,random_cost=coordinate_base(p,a,b,r)
    forbidden={None}
    for base in (sub,random_base):
        if base is not None:
            forbidden.update(base);forbidden.update(neg(P,p) for P in base)
    qs=[];qc=[];seen=set()
    for i in range(n):
        retry=0
        while True:
            Q,cost=target(p,a,b,f'target|{p}|{i}|{retry}',forbidden)
            if Q not in seen:break
            retry+=1
        qs.append(Q);qc.append(cost);seen.add(Q)
    return {'p':p,'a':a,'b':b,'r':r,'B':base_size(r),
        'target_law':'coordinate x rejection, random y sign, distinct and outside both bases',
        'subgroup':arm(p,a,r,sub,subcost,qs,qc,forbidden),
        'control':arm(p,a,r,random_base,random_cost,qs,qc,forbidden)}

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--stage',choices=('dev','final'),required=True)
    ap.add_argument('--targets',type=int,required=True);ap.add_argument('--output',required=True)
    args=ap.parse_args();assert args.targets>0
    curves=DEV if args.stage=='dev' else FINAL
    out={'schema':'prime-multsubgroup-triples-micro/v1','stage':args.stage,
         'seed_prefix':PREFIX,'curves':[one_curve(*c,args.targets) for c in curves]}
    with open(args.output,'w') as f:json.dump(out,f,indent=2,sort_keys=True);f.write('\n')
    for c in out['curves']:
        s=c['subgroup'];d=c['control']
        print(c['r'],c['B'],'D',s.get('base_cost',{}).get('selected_order'),
              'U/T',((s['triple_build']['unique_points'],s['triple_build']['labels'])
                     if s['available'] else None),'p_rel',s['p_rel'],
              'gate/sqrt(r)',round(s['gate_total']/c['r']**0.5)
                if s['gate_total'] else None,
              'control',round(d['gate_total']/c['r']**0.5))

if __name__=='__main__':main()
