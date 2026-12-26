#!/usr/bin/env python3
"""Independent direct-law audit of the frozen multiplier-base panel."""
import gzip
import hashlib
import itertools
import json
from pathlib import Path

ROOT = Path(__file__).parent


def add(P, Q, p, a):
    if P is None: return Q
    if Q is None: return P
    x, y = P
    u, v = Q
    if x == u and (y + v) % p == 0: return None
    if x == u:
        lam = ((3*x*x + a) * pow(2*y, -1, p)) % p
    else:
        lam = ((v-y) * pow(u-x, -1, p)) % p
    X = (lam*lam-x-u) % p
    return X, (lam*(x-X)-y) % p


def mul(P, k, p, a):
    R = None
    while k:
        if k & 1: R = add(R, P, p, a)
        k >>= 1
        if k: P = add(P, P, p, a)
    return R


def point(P):
    return None if P is None else tuple(P)


def digest(points):
    h = hashlib.sha256()
    for P in sorted(points,key=lambda v: (-1,-1) if v is None else v):
        h.update(("O" if P is None else f"{P[0]},{P[1]}").encode()+b"\n")
    return h.hexdigest()


def order(p,a,b):
    n=p+1
    for x in range(p):
        v=(x*x*x+a*x+b)%p
        if v:
            chi=pow(v,(p-1)//2,p)
            n += 1 if chi==1 else -1
    return n


def audit_row(row):
    p,a,b,r,n,m=(row[k] for k in ('p','a','b','r','N','m'))
    G,Q=point(row['G']),point(row['Q'])
    base=[point(P) for P in row['base']]
    assert order(p,a,b)==r
    assert mul(G,r,p,a) is None
    assert Q not in base and Q!=G and Q!=(G[0],(-G[1])%p)
    eff=[]
    for j,B in enumerate(base):
        for k in range(1,m+1):
            P=mul(B,k,p,a)
            if P not in [v[0] for v in eff]: eff.append((P,j,k))
    assert [[None if P is None else list(P),j,k] for P,j,k in eff]==row['effective']
    support=set(); rows=set()
    for mask in itertools.combinations(range(len(eff)),6):
        S=None; coeff=[0]*n
        for idx in mask:
            P,j,k=eff[idx]
            S=add(S,P,p,a); coeff[j]=(coeff[j]+k)%r
        support.add(S); rows.add(tuple(coeff))
    assert len(support)==row['six_support']
    assert digest(support)==row['six_support_sha256']
    assert len(rows)==row['canonical_row_count']
    triples={}
    for mask in itertools.combinations(range(len(eff)),3):
        S=None
        for idx in mask: S=add(S,eff[idx][0],p,a)
        triples.setdefault(S,[]).append(mask)
    assert sum(map(len,triples.values()))==row['triple_entries']
    assert len(triples)==row['triple_unique_sums']
    hits={v['i']:v for v in row['hits']}
    assert len(hits)==row['observed_hits']
    for src in row['sources']:
        i,aa,bb=src['i'],src['a'],src['b']
        assert aa==int.from_bytes(hashlib.sha256(f"prime-m6-multiplier/1/{r}/{i}/a".encode()).digest(),'big')%r
        assert bb==int.from_bytes(hashlib.sha256(f"prime-m6-multiplier/1/{r}/{i}/b".encode()).digest(),'big')%r
        R=add(mul(G,aa,p,a),mul(Q,bb,p,a),p,a)
        assert R==point(src['point'])
        assert (i in hits)==(R in support)
        if i in hits:
            h=hits[i]; S=None; coeff=[0]*n
            assert len(h['mask'])==6 and len(set(h['mask']))==6
            for idx in h['mask']:
                P,j,k=eff[idx]; S=add(S,P,p,a); coeff[j]=(coeff[j]+k)%r
            assert S==R and coeff==h['row']
    return {'r':r,'m':m,'order_verified':True,'support_verified':len(support),'sources_verified':len(row['sources']),'hits_verified':len(hits)}


def main():
    freeze=json.loads((ROOT/'candidate-freeze.json').read_text())
    packed=(ROOT/'candidate.json.gz').read_bytes()
    assert hashlib.sha256(packed).hexdigest()==freeze['gzip_sha256']
    raw=gzip.decompress(packed)
    assert hashlib.sha256(raw).hexdigest()==freeze['uncompressed_sha256']
    candidate=json.loads(raw)
    audited=[audit_row(row) for row in candidate['rows']]
    rho=json.loads((ROOT/'rho.json').read_text())
    assert rho['candidate_sha256']==freeze['uncompressed_sha256']
    for rc in rho['rows']:
        p,a,r=rc['p'],next(x['a'] for x in candidate['rows'] if x['r']==rc['r']),rc['r']
        G,Q=point(rc['G']),point(rc['Q'])
        d=rc['scalar']; assert rc['verified'] and not rc['censored']
        assert mul(G,d,p,a)==Q
        c=rc['collision']
        assert (c['a_old']-c['a_new']+(c['b_old']-c['b_new'])*d)%r==0
    result={'schema':'prime-m6-multiplier-audit/1','candidate_sha256':freeze['uncompressed_sha256'],'rows':audited,'rho_verified':len(rho['rows'])}
    (ROOT/'audit.json').write_text(json.dumps(result,sort_keys=True,indent=2)+'\n')
    print('audit passed',len(audited),'arms and',len(rho['rows']),'rho logs')

if __name__=='__main__': main()
