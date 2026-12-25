#!/usr/bin/env python3
"""Independent group arithmetic and label replay of frozen relation controls."""
import argparse,hashlib,itertools,json
from collections import defaultdict
from pathlib import Path

def add(P,Q,p,a):
    if P is None:return Q
    if Q is None:return P
    x,y=P;u,v=Q
    if x==u and (y+v)%p==0:return None
    if x==u:lam=((3*x*x+a)*pow(2*y,-1,p))%p
    else:lam=((v-y)*pow(u-x,-1,p))%p
    z=(lam*lam-x-u)%p
    return z,(lam*(x-z)-y)%p

def scalar(P,k,p,a):
    R=None
    while k:
        if k&1:R=add(R,P,p,a)
        P=add(P,P,p,a);k>>=1
    return R

def curve_order(p,a,b):
    squares=[0]*p
    for y in range(p):squares[y*y%p]+=1
    return 1+sum(squares[(x*x*x+a*x+b)%p] for x in range(p))

def generator(p,a,b):
    for x in range(p):
        z=(x*x*x+a*x+b)%p
        for y in range(1,p):
            if y*y%p==z:return x,min(y,p-y)
    raise AssertionError('generator absent')

def verify_base(p,a,b,base,D=None):
    pts=[tuple(P) for P in base]
    assert len(pts)==len(set(pts))
    assert len({P[0] for P in pts})==len(pts)
    for x,y in pts:
        assert (y*y-x*x*x-a*x-b)%p==0
        if D is not None:assert pow(x,D,p)==1
    return pts

def triple_truth(p,a,base):
    table=defaultdict(list)
    for I in itertools.combinations(range(len(base)),3):
        T=None
        for j in I:T=add(T,base[j],p,a)
        table[T].append(I)
    return table

def verify_witness(p,a,Q,base,w):
    if w is None:return False
    assert len(w)==6 and len(set(w))==6
    V=None
    for j in w:V=add(V,base[j],p,a)
    assert V==Q
    j=w[0];wrong=(base[j][0],-base[j][1]%p)
    V=None
    for k in w:V=add(V,wrong if k==j else base[k],p,a)
    assert V!=Q
    return True

def branches():
    p,a,b=101,2,3;T=(100,0)
    assert (T[1]**2-T[0]**3-a*T[0]-b)%p==0
    assert add(T,T,p,a) is None
    P=(3,6);assert (P[1]**2-P[0]**3-a*P[0]-b)%p==0
    nP=(P[0],-P[1]%p)
    assert add(P,nP,p,a) is None
    assert add(None,P,p,a)==P
    assert add(add(P,P,p,a),P,p,a)==add(P,add(P,P,p,a),p,a)
    return {'two_torsion':True,'fixed_negation_orbit':True,
        'repeated_abscissa':True,'all_equal_triple':True,
        'projective_infinity':True,'opposite_points':True}

def audit(micro,direct,rho):
    assert micro['stage']==direct['stage']== 'final'
    out=[];logs=witnesses=collision_rows=0
    for c,d,rc in zip(micro['curves'],direct['curves'],rho['curves']):
        p,a,b,r=(c[k] for k in ('p','a','b','r'))
        assert (p,r)==(d['p'],d['r'])==(rc['p'],rc['r'])
        assert curve_order(p,a,b)==r and r!=p
        G=generator(p,a,b);assert scalar(G,r,p,a) is None
        arms={}
        for name in ('subgroup','control'):
            arm=c[name]
            if not arm['available']:continue
            D=arm['base_cost'].get('selected_order') if name=='subgroup' else None
            base=verify_base(p,a,b,arm['base'],D)
            table=triple_truth(p,a,base)
            assert len(table)==arm['triple_build']['unique_points']
            assert sum(map(len,table.values()))==arm['triple_build']['labels']
            collision_rows+=sum(len(v)-1 for v in table.values())
            arms[name]=base
        Qs=set()
        for i,(s,t) in enumerate(zip(c['control']['samples'],rc['controls'])):
            Q=tuple(s['Q']);assert Q==tuple(t['Q'])
            assert Q not in Qs;Qs.add(Q)
            for base in arms.values():
                assert Q not in base and Q not in [(P[0],-P[1]%p) for P in base]
            for method in ('plain','negation_aware'):
                assert scalar(G,t[method]['log'],p,a)==Q
            assert t['plain']['log']==t['negation_aware']['log']
            logs+=1
            for name,base in arms.items():
                ss=c[name]['samples'][i]
                assert tuple(ss['Q'])==Q
                witnesses+=verify_witness(p,a,Q,base,ss['witness'])
            ds=d['samples'][i];assert tuple(ds['Q'])==Q
            witnesses+=verify_witness(p,a,Q,arms['control'],ds['witness'])
        out.append({'p':p,'r':r,'targets':len(Qs),'arms':list(arms)})
    return out,logs,witnesses,collision_rows

def main():
    ap=argparse.ArgumentParser()
    for name in ('micro','direct','rho','output'):ap.add_argument('--'+name,required=True)
    args=ap.parse_args();paths={k:Path(getattr(args,k)) for k in ('micro','direct','rho')}
    data={k:json.loads(v.read_text()) for k,v in paths.items()}
    curves,logs,witnesses,collisions=audit(**data)
    out={'schema':'prime-multsubgroup-triples-audit/v1','curves':curves,
        'verified_logs':logs,'verified_witnesses':witnesses,
        'triple_key_collisions':collisions,'branches':branches(),
        'input_sha256':{k:hashlib.sha256(v.read_bytes()).hexdigest()
                        for k,v in paths.items()}}
    Path(args.output).write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
    print(logs,'logs and',witnesses,'six-sum witnesses replayed')

if __name__=='__main__':main()
