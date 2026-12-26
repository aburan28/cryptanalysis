"""Independent Sage replay of held-out inputs, logs, and negation rho paths."""
import hashlib,json,math,sys
from sage.all import GF,EllipticCurve
D=json.load(open(sys.argv[1]));B=json.load(open(sys.argv[2]));S=json.load(open(sys.argv[3]));master=bytes.fromhex(S['master_hex'])
def word(ci,domain,k):
    z=master+b'\0'+S['study'].encode()+b'\0'+str(ci).encode()+b'\0'+domain.encode()+b'\0'+k.to_bytes(8,'big')
    return int.from_bytes(hashlib.sha256(z).digest()[:8],'big')
def partition(P,E):
    if P==E(0):return 0
    z=int(P[0]).to_bytes(8,'big')+int(P[1]).to_bytes(8,'big')
    return int.from_bytes(hashlib.sha256(z).digest()[:2],'big')%32
def canonical(P,u,v,E,r):
    if P!=E(0) and int(P[1])&1:return -P,(-u)%r,(-v)%r
    return P,u,v
for ci,d in enumerate(D['curves']):
    original=B['curves'][ci]
    p,a,b,r,n=(d[k] for k in ('p','a','b','r','N'))
    K=GF(p);E=EllipticCurve(K,[a,b]);assert E.is_ordinary() and E.cardinality()==r
    G=E(K(d['G'][0]),K(d['G'][1]));assert [int(G[0]),int(G[1])]==original['generator']
    used={P[0] for P in original['base']+original['targets']};chosen=[]
    lo=(2*p+2)//3;width=p-lo
    for k,(x,why) in enumerate(d['holdout_attempts']):
        assert x==lo+word(ci,'holdout',k)%width
        rhs=K(x*x*x+a*x+b)
        if x in used:reason='duplicate_x'
        elif not rhs.is_square():reason='nonsquare'
        else:
            reason='accepted';y=int(rhs.sqrt());y=y if y%2==0 else p-y
            used.add(x);chosen.append([x,y])
        assert reason==why
    assert chosen==d['holdouts'] and len(chosen)==2
    for ti,t in enumerate(d['targets']):
        Q=E(K(chosen[ti][0]),K(chosen[ti][1]));assert list(t['Q'])==chosen[ti]
        assert t['index_log']==t['rho_log'] and t['index_log']*G==Q
        assert t['index_digest']==original['cyclic_table_sha256']
        assert t['index_cost']['ec_add']==r
        seen={};found=None
        for restart,record in enumerate(t['rho_restarts']):
            jumps=[]
            for j in range(32):
                z=(ti*64+restart)*32+j
                ju=word(ci,'rho/jump/a',z)%r;jv=word(ci,'rho/jump/b',z)%r
                if ju==0 and jv==0:ju=1
                jumps.append((ju*G+jv*Q,ju,jv))
            u=word(ci,'rho/start/u',ti*64+restart)%r
            v=word(ci,'rho/start/v',ti*64+restart)%r
            start=canonical(u*G+v*Q,u,v,E,r)
            def observe(state):
                P,u,v=state
                if P not in seen:
                    seen[P]=(u,v);return None,False
                old=seen[P];den=(old[1]-v)%r
                if den:return ((u-old[0])*pow(den,-1,r))%r,True
                return None,True
            found,_=observe(start)
            tortoise=start;hare=start;power=lam=1;steps=0;status='limit'
            while steps<40*math.isqrt(r)+40 and found is None:
                P,u,v=hare;J,du,dv=jumps[partition(P,E)]
                hare=canonical(P+J,(u+du)%r,(v+dv)%r,E,r);steps+=1
                found,duplicate=observe(hare)
                if found is not None:status='solved';break
                if duplicate or tortoise[0]==hare[0]:status='fruitless';break
                if power==lam:tortoise=hare;power*=2;lam=0
                lam+=1
            assert steps==record['steps'] and status==record['status']
            if found is not None:break
        assert found==t['rho_log'] and len(seen)==t['rho_table']['entries']
        print(f"replayed r={r} target={ti} log={found} rho_steps={sum(x['steps'] for x in t['rho_restarts'])}")
print('all eight cold coordinate-only logs and rho paths independently verified')
