#!/usr/bin/env python3
"""Independent affine-law replay of frozen dual-line and direct witnesses."""

import gzip
import hashlib
import itertools
import json
from pathlib import Path


HERE = Path(__file__).parent


def add(P, Q, p, a):
    if P is None:
        return Q
    if Q is None:
        return P
    x, y = P
    u, v = Q
    if x == u and (y+v) % p == 0:
        return None
    if P == Q:
        m = (3*x*x+a)*pow(2*y, -1, p) % p
    else:
        m = (v-y)*pow(u-x, -1, p) % p
    z = (m*m-x-u) % p
    return z, (m*(x-z)-y) % p


def mul(P, k, p, a):
    out = None
    while k:
        if k & 1:
            out = add(out,P,p,a)
        P = add(P,P,p,a)
        k >>= 1
    return out


def neg(P,p):
    return None if P is None else (P[0],-P[1]%p)


def draw(mod,tag,start=0):
    lim=(1<<256)//mod*mod
    for nonce in itertools.count(start):
        z=int.from_bytes(hashlib.sha256(f'{tag}/{nonce}'.encode()).digest(),'big')
        if z<lim:
            return z%mod,nonce


def point_x(p,a,b,x):
    rhs=(x*x*x+a*x+b)%p
    if rhs==0:
        return x,0
    if pow(rhs,(p-1)//2,p)!=1:
        return None
    y=pow(rhs,(p+1)//4,p)
    assert y*y%p==rhs
    return x, y if y%2==0 else p-y


def reproduce_base(p,a,b,r,n,G,Q):
    out=[];tests=0
    for i in range(n):
        nonce=0
        while True:
            x,nonce=draw(p,f'prime-m6-dual/1/base/{r}/{i}',nonce)
            tests+=1
            P=point_x(p,a,b,x)
            if P is not None and P not in (G,Q,neg(G,p),neg(Q,p)) and all(P[0]!=Z[0] for Z in out):
                out.append(P)
                break
            nonce+=1
    return out,tests


def witness_sum(base, groups, p, a):
    labels=[j for group in groups for j in group]
    assert len(labels)==6 and len(set(labels))==6
    out=None
    for j in labels:
        out=add(out,base[j],p,a)
    return out


def support(base,p,a):
    out=set()
    for six in itertools.combinations(range(len(base)),6):
        P=None
        for j in six:
            P=add(P,base[j],p,a)
        out.add(P)
    return out


def exceptional_controls():
    p,a,b=101,2,98
    T2=(1,0)
    assert (T2[1]**2-T2[0]**3-a*T2[0]-b)%p==0
    assert add(T2,T2,p,a) is None  # tangent is vertical, fixed negation orbit.
    assert add(None,T2,p,a)==T2 and add(T2,None,p,a)==T2
    P=(2,3)
    assert (P[1]**2-P[0]**3-a*P[0]-b)%p==0
    assert add(P,neg(P,p),p,a) is None  # repeated abscissa, inverse branch.
    assert add(add(P,P,p,a),P,p,a)==mul(P,3,p,a)  # all-equal triple.
    assert add(P,T2,p,a)!=add(P,neg(T2,p),p,a) or neg(T2,p)==T2
    return {'p':p,'fid':101,'status':'P','two_torsion':True,
            'projective_infinity':True,'inverse_x':True,'all_equal':True}


def main():
    packed=(HERE/'candidate.json.gz').read_bytes()
    freeze=json.loads((HERE/'candidate-freeze.json').read_text())
    assert hashlib.sha256(packed).hexdigest()==freeze['gzip_sha256']
    raw=gzip.decompress(packed)
    assert hashlib.sha256(raw).hexdigest()==freeze['uncompressed_sha256']
    data=json.loads(raw)
    rho_bytes=(HERE/'rho-reference.json').read_bytes()
    rho=json.loads(rho_bytes)
    assert len(data['rows'])==len(rho['rows'])==4
    audited=[]
    for row,rr in zip(data['rows'],rho['rows']):
        p,a,b,r,n=(row[k] for k in ('p','a','b','r','N'))
        G,Q=tuple(row['G']),tuple(row['Q'])
        assert rr['p']==p and rr['r']==r and tuple(rr['Q'])==Q and tuple(rr['G'])==G
        assert mul(G,r,p,a) is None and mul(Q,r,p,a) is None
        assert rr['verified'] and mul(G,rr['scalar'],p,a)==Q
        base,tests=reproduce_base(p,a,b,r,n,G,Q)
        assert base==[tuple(P) for P in row['base']]
        assert tests==row['base_x_tests']
        sums=support(base,p,a)
        hits=0;duals=0;directs=0
        for i,z in enumerate(row['natural']):
            word,nonce=draw(r-1,f'prime-m6-dual/1/source/{r}/{i}')
            u=word+1
            T=add(Q,mul(G,u,p,a),p,a)
            assert (u,nonce)==(z['u'],z['nonce']) and T==tuple(z['T'])
            truth=T in sums
            assert z['dual_hit']==z['direct_hit']==truth
            hits+=truth
            if truth:
                assert witness_sum(base,z['dual_witness'],p,a)==T
                assert witness_sum(base,z['direct_witness'],p,a)==T
                duals+=1;directs+=1
            else:
                assert z['dual_witness'] is None and z['direct_witness'] is None
        assert hits==row['hits']==duals==directs
        audited.append({'r':r,'base_x_tests':tests,'support_size':len(sums),
                        'natural_true':hits,'dual_verified':duals,'direct_verified':directs,
                        'rho_scalar':rr['scalar'],'rho_cold_fp_ops':rr['total_fp_ops']})
    out={'schema':'prime-m6-dual-line-audit/1','candidate_sha256':freeze['uncompressed_sha256'],
         'rho_reference_sha256':hashlib.sha256(rho_bytes).hexdigest(),
         'exceptional_controls':exceptional_controls(),'rows':audited}
    (HERE/'audit.json').write_text(json.dumps(out,sort_keys=True,indent=2)+'\n')
    print('audit passed',len(audited),'rungs',sum(x['natural_true'] for x in audited),'natural relations')


if __name__=='__main__':
    main()
