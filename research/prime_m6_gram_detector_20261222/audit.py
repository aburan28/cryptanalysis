#!/usr/bin/env python3
"""Independent direct-law and modular-matrix audit of the Gram detector."""
import gzip
import hashlib
import itertools
import json
from pathlib import Path

HERE = Path(__file__).parent


def pt(v):
    return None if v is None else tuple(v)


def add(P, Q, p, a):
    if P is None: return Q
    if Q is None: return P
    x,y=P; u,v=Q
    if x==u and (y+v)%p==0: return None
    z=((3*x*x+a)*pow(2*y,-1,p))%p if x==u else ((v-y)*pow(u-x,-1,p))%p
    X=(z*z-x-u)%p
    return X,(z*(x-X)-y)%p


def mul(P,k,p,a):
    R=None
    while k:
        if k&1:R=add(R,P,p,a)
        k>>=1
        if k:P=add(P,P,p,a)
    return R


def neg(P,p):
    return None if P is None else (P[0],(-P[1])%p)


def curve_order(p,a,b):
    n=p+1
    for x in range(p):
        v=(x*x*x+a*x+b)%p
        if v:n+=1 if pow(v,(p-1)//2,p)==1 else -1
    return n


def basis(P,p):
    x,y=P
    return (1,x,y,x*x%p,x*y%p,x*x*x%p,x*x*y%p)


def derivative(P,p,a):
    x,y=P
    if y:
        dx=1;dy=(3*x*x+a)*pow(2*y,-1,p)%p
    else:
        assert (3*x*x+a)%p
        dx=0;dy=1
    return (0,dx,dy,2*x*dx%p,(y*dx+x*dy)%p,3*x*x*dx%p,(2*x*y*dx+x*x*dy)%p)


def matrix(base,R,p,a):
    assert len(base)==len(set(base))
    cols=[]; ref=None if R is None else basis(R,p)
    for P in base:
        if R is None: col=basis(P,p)[:6]
        elif P==R: col=derivative(P,p,a)[1:]
        else: col=tuple((u-v)%p for u,v in zip(basis(P,p)[1:],ref[1:]))
        cols.append(col)
    return [[cols[j][i] for j in range(len(cols))] for i in range(6)]


def determinant(M,p):
    A=[row[:] for row in M]
    n=len(A); d=1
    for col in range(n):
        found=next((j for j in range(col,n) if A[j][col]%p),None)
        if found is None:return 0
        if found!=col:
            A[col],A[found]=A[found],A[col]
            d=-d
        v=A[col][col]%p
        d=d*v%p
        iv=pow(v,-1,p)
        for i in range(col+1,n):
            factor=A[i][col]*iv%p
            for j in range(col+1,n):
                A[i][j]=(A[i][j]-factor*A[col][j])%p
            A[i][col]=0
    return d%p


def gram_det(H,p):
    N=len(H[0]);A=[[sum(H[i][k]*H[j][k] for k in range(N))%p for j in range(6)] for i in range(6)]
    return determinant(A,p)


def digest(points):
    h=hashlib.sha256()
    for P in sorted(points,key=lambda v:(-1,-1) if v is None else v):
        h.update(("O" if P is None else f"{P[0]},{P[1]}").encode()+b"\n")
    return h.hexdigest()


def one(row):
    p,a,b,r,n=(row[k] for k in ('p','a','b','r','N'))
    assert curve_order(p,a,b)==r and (p+1-r)%p
    G,Q=pt(row['G']),pt(row['Q']);base=[pt(P) for P in row['base']]
    assert mul(G,r,p,a) is None
    assert Q not in base and Q!=G and Q!=neg(G,p)
    support={}
    for mask in itertools.combinations(range(n),6):
        S=None
        for j in mask:S=add(S,base[j],p,a)
        support.setdefault(S,mask)
    assert len(support)==row['support_size'] and digest(support)==row['support_sha256']
    assert len(row['natural'])==256
    tp=fn=fp=tn=0
    for v in row['natural']:
        i,aa,bb=v['i'],v['a'],v['b']
        for kind,z in (('a',aa),('b',bb)):
            h=hashlib.sha256(f"prime-m6-gram/1/{r}/{i}/{kind}".encode()).digest()
            assert z==int.from_bytes(h,'big')%r
        T=add(mul(G,aa,p,a),mul(Q,bb,p,a),p,a)
        R=neg(T,p)
        assert T==pt(v['T']) and R==pt(v['R'])
        H=matrix(base,R,p,a)
        gd=gram_det(H,p)
        assert gd==v['gram_det'] and bool(gd==0)==v['detector']
        truth=T in support
        assert truth==v['truth']
        if truth and gd==0:tp+=1
        elif truth:fn+=1
        elif gd==0:fp+=1
        else:tn+=1
    planted_nonzero=0
    for v in row['controls']:
        T,R=pt(v['T']),pt(v['R']);mask=tuple(v['mask'])
        assert T in support and R==neg(T,p)
        S=None
        for j in mask:S=add(S,base[j],p,a)
        assert S==T
        H=matrix(base,R,p,a)
        minor=determinant([[H[i][j] for j in mask] for i in range(6)],p)
        gd=gram_det(H,p)
        assert minor==0==v['minor_det'] and gd==v['gram_det']
        planted_nonzero+=bool(gd)
    if r==4073:
        R=pt(row['controls'][0]['R'])
        H=matrix(base,R,p,a)
        sum_squares=0
        for mask in itertools.combinations(range(n),6):
            d=determinant([[H[i][j] for j in mask] for i in range(6)],p)
            sum_squares=(sum_squares+d*d)%p
        assert sum_squares==gram_det(H,p)
        R=pt(row['natural'][0]['R'])
        H=matrix(base,R,p,a)
        for mask in itertools.islice(itertools.combinations(range(n),6),50):
            S=None
            for j in mask:S=add(S,base[j],p,a)
            d=determinant([[H[i][j] for j in mask] for i in range(6)],p)
            assert (d==0)==(S==neg(R,p))
    for key,R in (('infinity',None),('coincident',base[0])):
        assert pt(row['special'][key]['R'])==R
        assert gram_det(matrix(base,R,p,a),p)==row['special'][key]['gram_det']
        assert (neg(R,p) in support)==row['special'][key]['truth']
    assert row['special']['duplicate_rejected']
    w=row['special']['wrong_sign'];T=pt(w['T'])
    assert w['right_truth'] and not w['wrong_truth'] and pt(w['wrong_R'])==T and pt(w['right_R'])==neg(T,p)
    return {'r':r,'support':len(support),'natural_tp':tp,'natural_fn':fn,'natural_fp':fp,'natural_tn':tn,'control_nonzero_gram':planted_nonzero,'curve_order_verified':True}


def exceptional_controls():
    p,a,b=101,2,98
    assert curve_order(p,a,b)==96 and p+1-96==6
    points=[(x,y) for x in range(p) for y in range(p)
            if (y*y-x*x*x-a*x-b)%p==0]
    base=[(1,0)]+[P for P in points if P!=(1,0)][:11]
    out=[]
    for label,R,mask in [('infinity',None,(0,1,2,3,8,9)),
                          ('two_torsion_coincident',(1,0),(0,1,3,5,6,9))]:
        H=matrix(base,R,p,a)
        S=None
        for j in mask:S=add(S,base[j],p,a)
        d=determinant([[H[i][j] for j in mask] for i in range(6)],p)
        gd=gram_det(H,p)
        assert S==neg(R,p) and d==0 and gd!=0
        out.append({'branch':label,'p':p,'mask':mask,'minor_det':d,'gram_det':gd})
    try:matrix(base[:5]+[base[0]]+base[6:],None,p,a)
    except AssertionError:pass
    else:raise AssertionError('duplicate base was accepted')
    return out


def main():
    freeze=json.loads((HERE/'candidate-freeze.json').read_text())
    packed=(HERE/'candidate.json.gz').read_bytes(); assert hashlib.sha256(packed).hexdigest()==freeze['gzip_sha256']
    raw=gzip.decompress(packed); assert hashlib.sha256(raw).hexdigest()==freeze['uncompressed_sha256']
    candidate=json.loads(raw)
    audited=[one(row) for row in candidate['rows']]
    branch=candidate['two_torsion_branch']
    assert branch['p']==101 and branch['order']==96 and curve_order(101,2,98)==96
    assert derivative((1,0),101,2)[1:]==(0,1,0,1,0,1)
    rho=json.loads((HERE/'rho.json').read_text())
    assert rho['candidate_sha256']==freeze['uncompressed_sha256']
    for v in rho['rows']:
        row=next(row for row in candidate['rows'] if row['r']==v['r'])
        p,a,r=row['p'],row['a'],row['r']
        G,Q=pt(v['G']),pt(v['Q']);d=v['scalar']
        assert v['verified'] and not v['censored'] and mul(G,d,p,a)==Q
        c=v['collision']
        assert (c['a_old']-c['a_new']+(c['b_old']-c['b_new'])*d)%r==0
    out={'schema':'prime-m6-gram-audit/1','candidate_sha256':freeze['uncompressed_sha256'],'rows':audited,'rho_verified':len(rho['rows']),'two_torsion_verified':True,'exceptional_controls':exceptional_controls()}
    (HERE/'audit.json').write_text(json.dumps(out,sort_keys=True,indent=2)+'\n')
    print('audit passed',len(audited),'rungs',sum(x['natural_fn'] for x in audited),'natural false negatives',len(rho['rows']),'rho logs')

if __name__=='__main__':main()
