#!/usr/bin/env python3
"""Independent affine-law and direct-curve replay of frozen structured bases."""
import hashlib
import itertools
import json
from pathlib import Path

HERE=Path(__file__).resolve().parent


def add(P,Q,a,p):
    if P is None:return Q
    if Q is None:return P
    x,y=P;u,v=Q
    if x==u and (y+v)%p==0:return None
    s=((3*x*x+a)*pow(2*y,-1,p))%p if P==Q else ((v-y)*pow(u-x,-1,p))%p
    X=(s*s-x-u)%p
    return X,(s*(x-X)-y)%p


def mul(k,P,a,p):
    T=None
    while k:
        if k&1:T=add(T,P,a,p)
        P=add(P,P,a,p);k>>=1
    return T


def group_sum(points,a,p):
    R=None
    for P in points:R=add(R,P,a,p)
    return R


def ev(coeff,x,p):
    z=0
    for c in reversed(coeff):z=(z*x+c)%p
    return z


def unbiased(label,n):
    cap=(1<<256)//n*n
    for j in range(1000):
        v=int.from_bytes(hashlib.sha256(f'{label}/{j}'.encode()).digest(),'big')
        if v<cap:return v%n
    raise RuntimeError('SHA rejection exhausted')


def rank(mat,p):
    A=[list(row) for row in mat];k=0
    if not A:return 0
    for col in range(len(A[0])):
        q=next((i for i in range(k,len(A)) if A[i][col]%p),None)
        if q is None:continue
        A[k],A[q]=A[q],A[k]
        z=pow(A[k][col],-1,p);A[k]=[(v*z)%p for v in A[k]]
        for i in range(k+1,len(A)):
            z=A[i][col]
            A[i]=[(v-z*w)%p for v,w in zip(A[i],A[k])]
        k+=1
        if k==len(A):break
    return k


def main():
    curves=json.loads((HERE/'curve-selection.json').read_text())['chosen']
    blobs=[json.loads((HERE/f'candidate-{panel}.json').read_text()) for panel in ('dev','holdout')]
    summaries={m['p']:m for blob in blobs for m in blob['summaries']}
    probes=[x for blob in blobs for x in blob['probes']]
    controls=json.loads((HERE/'controls.json').read_text())
    out=[]
    for row in curves:
        p,a,b,r,N=(row[k] for k in ('p','a','b','r','N'))
        roots=[[] for _ in range(p)]
        for y in range(p):roots[y*y%p].append(y)
        points=[(x,y) for x in range(p) for y in roots[(x*x*x+a*x+b)%p]]
        assert len(points)+1==r
        G=tuple(row['G']);base=list(map(tuple,row['base']));targets=list(map(tuple,row['targets']))
        assert mul(r,G,a,p) is None and len(set(base))==N
        assert group_sum(base,a,p) is None
        coeff=row['coefficients'];nx=N//2+1
        zero_set=set()
        for x,y in points:
            if (ev(coeff[:nx],x,p)+y*ev(coeff[nx:],x,p))%p==0:zero_set.add((x,y))
        assert zero_set==set(base)
        assert row['root_meta']['norm_degree']==N

        support={};distinct_support=set();triple=set()
        for tup in itertools.combinations_with_replacement(range(N),3):
            triple.add(group_sum((base[i] for i in tup),a,p))
        for tup in itertools.combinations_with_replacement(range(N),6):
            P=group_sum((base[i] for i in tup),a,p)
            support.setdefault(P,[]).append(tup)
            if len(set(tup))==6:distinct_support.add(P)
        summary=summaries[p]
        assert len(support)==summary['S'] and len(distinct_support)==summary['S_distinct']
        assert len(triple)==summary['triple_keys']
        assert sum(map(len,support.values()))==summary['canonical_six']

        local=[q for q in probes if q['p']==p]
        assert len(local)==1024
        assert sorted((q['target_index'],q['trial']) for q in local)==list(itertools.product(range(4),range(256)))
        rows=[[1]*N+[0]*4];hit_counts=[0]*4;distinct_counts=[0]*4
        for q in local:
            i,t=q['target_index'],q['trial']
            u=unbiased(f'mask/{p}/{i}/{t}',r)
            S=add(targets[i],mul(u,G,a,p),a,p)
            assert u==q['u'] and S==(tuple(q['source']) if q['source'] is not None else None)
            hit=S in support;dhit=S in distinct_support
            assert hit==q['hit'] and dhit==q['distinct_hit']==q['complement_hit']
            if hit:
                hit_counts[i]+=1
                v=q['canonical_coefficients']
                assert len(v)==N and sum(v)==6
                assert group_sum((base[j] for j in range(N) for _ in range(v[j])),a,p)==S
                eq=list(v)+[0]*4;eq[N+i]=-1;rows.append(eq)
                wrong=list(v);wrong[0]=(wrong[0]+1)%r
                assert group_sum((base[j] for j in range(N) for _ in range(wrong[j])),a,p)!=S
            distinct_counts[i]+=dhit
        found=[]
        for c in (z for z in controls if z['p']==p):
            Q=tuple(c['target']);k=c['bsgs']['log']
            assert k==c['rho32']['log'] and mul(k,G,a,p)==Q
            assert Q==targets[c['target_index']]
            found.append(k)
        assert len(found)==4
        x0=next(x for x in range(p) if len(roots[(x*x*x+a*x+b)%p])==2)
        double=[(x,y) for x,y in points if (x-x0)%p==0]
        assert len(double)==2
        # A square of a vertical factor has a repeated norm root but the same two points.
        assert [(x,y) for x,y in points if (x-x0)**2%p==0]==double
        assert all(y for x,y in points if x==x0)
        result=dict(p=p,r=r,N=N,base_zero_count=len(zero_set),curve_points=len(points),
                    six_support=len(support),distinct_six_support=len(distinct_support),
                    triple_keys=len(triple),probes=len(local),hits=hit_counts,
                    distinct_hits=distinct_counts,known_divisor_rank=1,
                    observed_augmented_rank=rank(rows,r),columns=N+4,
                    control_logs=found,directed_vertical_points=len(double),
                    wrong_coefficient_rejections=sum(hit_counts))
        out.append(result);print(json.dumps(result),flush=True)
    (HERE/'audit.json').write_text(json.dumps(out,indent=2)+'\n')


if __name__=='__main__':main()
