"""Independent integer-arithmetic replay of radix six and matched rho receipts."""
import argparse
import json
from micro import Ops, table_build, query


def add(P,Q,p,a):
    if P is None:return Q
    if Q is None:return P
    x,y=P;u,v=Q
    if x==u and (y+v)%p==0:return None
    if x==u:lam=((3*x*x+a)*pow(2*y,-1,p))%p
    else:lam=((v-y)*pow(u-x,-1,p))%p
    z=(lam*lam-x-u)%p
    return z,(lam*(x-z)-y)%p


def mul(P,k,p,a):
    R=None
    while k:
        if k&1:R=add(R,P,p,a)
        P=add(P,P,p,a);k>>=1
    return R


def card(p,a,b):
    squares=[0]*p
    for y in range(p):squares[y*y%p]+=1
    return 1+sum(squares[(x*x*x+a*x+b)%p] for x in range(p))


def run(micro,rho):
    assert micro['stage']==rho['stage']
    audit={'stage':micro['stage'],'curves':[]}
    for c,z in zip(micro['curves'],rho['curves']):
        p,a,b,r,B=(c[k] for k in ('p','a','b','r','B'))
        assert (p,r)==(z['p'],z['r']) and (4*a*a*a+27*b*b)%p
        assert card(p,a,b)==r and B**6>=r and (B-1)**6<r
        G=tuple(c['G']);assert mul(G,r,p,a) is None and G is not None
        assert add(G,(G[0],-G[1]%p),p,a) is None
        assert add(None,G,p,a)==G and add(G,None,p,a)==G
        assert add(G,G,p,a)==mul(G,2,p,a)
        assert c['table_size']==B**3
        used=set();offsets=[]
        for j in range(6):
            for offset in range(1,r):
                labels={(offset+digit*B**j)%r for digit in range(B)}
                if 0 not in labels and len(labels)==B and not used.intersection(labels):break
            else:raise AssertionError('no disjoint block')
            offsets.append(offset);used.update(labels)
        assert offsets==c['block_offsets'] and len(used)==6*B
        assert c['shift_scalar']==sum(offsets)%r
        assert all((x*x*x+a*x+b)%p for x in range(p))
        direct_table,H=table_build(Ops(p),G,a,B)
        shift=mul(G,c['shift_scalar'],p,a)
        directed=[0,1,2,B**3-1,B**3,r-1]
        for d0 in directed:
            Q0=mul(G,d0,p,a)
            recovered,_=query(Ops(p),G,Q0,H,shift,c['shift_scalar'],a,r,B,direct_table)
            assert recovered==d0
        assert c['p_rel_exact_uniform']==B**3/r
        verified=0;high_x=0
        for s,t in zip(c['samples'],z['controls']):
            Q=tuple(s['Q']);d=s['log']
            assert Q==tuple(t['Q']) and p//2<=Q[0]<p
            assert Q[1]==min(Q[1],p-Q[1]) and Q!=G
            assert 0<=d<r and mul(G,d,p,a)==Q
            assert d==t['plain']['log']==t['negation_aware']['log']
            pieces=[];v=(d-c['shift_scalar'])%r
            for j in range(6):
                digit=v%B;v//=B
                pieces.append(mul(G,offsets[j]+digit*B**j,p,a))
            assert v==0
            total=None
            for P in pieces:total=add(total,P,p,a)
            assert total==Q
            assert mul(G,d+1,p,a)!=Q
            assert mul(G,d,p,a)!=(Q[0],-Q[1]%p)
            assert s['query']['lookups']==((d-c['shift_scalar'])%r)//B**3+1
            high_x+=Q[0]>=p//2;verified+=1
        assert verified==c['n']==len(z['controls'])
        audit['curves'].append({'p':p,'r':r,'verified_targets':verified,
            'verified_six_summands':verified,'high_x_targets':high_x,
            'group_order':r,'generator_order':r,'directed_logs':directed,
            'exceptional_checks':['infinity','opposite_same_x','doubling',
            'wrong_sign','wrong_log','singular_reject','no_2_torsion',
            'radix_boundary','radix_tail','coincident_target','disjoint_labels']})
    return audit


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--micro',required=True)
    ap.add_argument('--rho',required=True);ap.add_argument('--output',required=True)
    args=ap.parse_args();result=run(json.load(open(args.micro)),json.load(open(args.rho)))
    with open(args.output,'w') as f:json.dump(result,f,sort_keys=True,indent=2);f.write('\n')
    print(result)

if __name__=='__main__':main()
