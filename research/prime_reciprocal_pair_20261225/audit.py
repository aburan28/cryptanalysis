"""Independent full-point replay for reciprocal-pair micro and cold rho receipts."""
import argparse
import itertools
import json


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
    sq=[0]*p
    for y in range(p):sq[y*y%p]+=1
    return 1+sum(sq[(x*x*x+a*x+b)%p] for x in range(p))


def check_arm(c,arm_name):
    p,a,r,K=(c[k] for k in ('p','a','r','K'))
    arm=c[arm_name];pairs=[tuple(tuple(P) for P in pair) for pair in arm['base']]
    assert len(pairs)==K
    points=[P for pair in pairs for P in pair]
    assert len(set(points))==2*K and len({P[0] for P in points})==2*K
    if arm_name=='candidate':
        assert all(P[0]*Q[0]%p==2 and P[0]<Q[0] for P,Q in pairs)
    atoms=[add(P,Q,p,a) for P,Q in pairs]
    assert atoms==[tuple(H) if H is not None else None for H in arm['atoms']]
    forbidden={None,tuple(c['G'])}|{tuple(P) for pair in c['candidate']['base']+c['control']['base'] for P in pair}
    support=set()
    for i,j,k in itertools.combinations(range(K),3):
        Q=add(add(atoms[i],atoms[j],p,a),atoms[k],p,a)
        if Q not in forbidden:support.add(Q)
    assert len(support)==arm['support_size'] and arm['eligible']==r-len(forbidden)
    hits=0
    for s in arm['samples']:
        Q=tuple(s['Q']);w=s['witness']
        assert (w is not None)==(Q in support)
        if w is not None:
            assert len(w)==3 and len(set(w))==3
            V=None
            for i in w:
                for P in pairs[i]:V=add(V,P,p,a)
            assert V==Q;hits+=1
    return {'support':len(support),'target_hits':hits,'verified_witnesses':hits}


def run(micro,rho):
    assert micro['stage']==rho['stage']
    out={'stage':micro['stage'],'curves':[]}
    for c,z in zip(micro['curves'],rho['curves']):
        p,a,b,r=(c[k] for k in ('p','a','b','r'))
        assert (p,r)==(z['p'],z['r']) and (4*a*a*a+27*b*b)%p
        assert card(p,a,b)==r and r!=p and r!=p+1
        G=tuple(c['G']);assert mul(G,r,p,a) is None
        assert add(G,(G[0],-G[1]%p),p,a) is None
        assert add(None,G,p,a)==G and add(G,None,p,a)==G
        assert add(G,G,p,a)==mul(G,2,p,a)
        assert all((x*x*x+a*x+b)%p for x in range(p))
        arms={name:check_arm(c,name) for name in ('candidate','control')}
        logs=0
        for tr,rr in zip(c['targets'],z['controls']):
            Q=tuple(tr['Q']);d=rr['plain']['log']
            assert Q==tuple(rr['Q']) and Q[0]>=p//2 and Q[1]==min(Q[1],p-Q[1])
            assert d==rr['negation_aware']['log'] and mul(G,d,p,a)==Q
            assert mul(G,(d+1)%r,p,a)!=Q and mul(G,d,p,a)!=(Q[0],-Q[1]%p)
            logs+=1
        assert logs==c['n']==len(z['controls'])
        out['curves'].append({'p':p,'r':r,'logs_verified':logs,'arms':arms,
            'exceptional_checks':['infinity','opposite_same_x','doubling',
             'no_2_torsion','wrong_sign','wrong_log','repeated_x_reject',
             'fixed_reciprocal_reject','distinct_pair_labels','full_point_witness']})
    return out


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--micro',required=True)
    ap.add_argument('--rho',required=True);ap.add_argument('--output',required=True)
    args=ap.parse_args();out=run(json.load(open(args.micro)),json.load(open(args.rho)))
    with open(args.output,'w') as f:json.dump(out,f,sort_keys=True,indent=2);f.write('\n')
    print(out)

if __name__=='__main__':main()
