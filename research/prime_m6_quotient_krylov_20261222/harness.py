#!/usr/bin/env python3
"""Exact natural selector census and one dense quotient-algebra matvec."""
import itertools
import json
import math
import resource
from pathlib import Path
from arith import Field, at_x, add, neg, digest_points

HERE = Path(__file__).resolve().parent
PANEL = json.loads((HERE / "INPUTS.json").read_text())["panel"]


def select(p, a, b, n):
    f = Field(p)
    found = []
    rejected = 0
    for x in range(p//3):
        if len(found) == n+1:
            break
        pt = at_x(p,a,b,x,f)
        if pt is None:
            rejected += 1
        else:
            found.append(pt)
    assert len(found) == n+1
    qscan = Field(p)
    q_rejected = 0
    for x in range(p//2,p):
        q = at_x(p,a,b,x,qscan)
        if q is not None:
            break
        q_rejected += 1
    return found[0], found[1:], q, f, qscan, rejected, q_rejected


def polynomial(roots,p):
    f=Field(p)
    coeffs=[1]
    for z in roots:
        nxt=[0]*(len(coeffs)+1)
        for i,c in enumerate(coeffs):
            nxt[i]=f.sub(nxt[i],f.mul(z,c))
            nxt[i+1]=f.add(nxt[i+1],c)
        coeffs=nxt
    return coeffs,f


def s3_coeff(u,v,a,b,f):
    uv=f.mul(u,v)
    summ=f.add(u,v)
    c2=f.sqr(f.sub(u,v))
    inner=f.add(f.mul(summ,f.add(uv,a)),(2*b)%f.p)
    c1=f.sub(0,f.mul(2,inner))
    c0=f.sub(f.sqr(f.sub(uv,a)),f.mul((4*b)%f.p,summ))
    return c2,c1,c0


def values(nodes,roots,a,b,p):
    f=Field(p)
    out=[]
    for u in nodes:
        for v in nodes:
            c2,c1,c0=s3_coeff(u,v,a,b,f)
            h=1
            for z in roots:
                q=f.add(f.mul(f.add(f.mul(c2,z),c1),z),c0)
                h=f.mul(h,q)
            out.append(h)
    return out,f


def scalar_map(g,a,p,r):
    audit=Field(p)
    point=None
    mapping={}
    for k in range(r):
        assert point not in mapping
        mapping[point]=k
        point=add(point,g,a,audit)
    assert point is None and len(mapping)==r
    return mapping,audit


def signed_selector(pair_scalars,base_scalars,valid,q_scalar,r):
    # Exact support of finite-x S3 zeros; integer arithmetic is audit-only.
    signed=set()
    nonidentity=[k for k in pair_scalars if k]
    for a in nonidentity:
        for b in nonidentity:
            for u in (a,-a):
                for v in (b,-b):
                    t=(u+v)%r
                    if t:
                        signed.add(t)
    eligible=set(range(1,r))-base_scalars
    selected=set()
    for c in pair_scalars:
        selected.update((c+t)%r for t in signed)
    selected.intersection_update(eligible)
    tp=len(selected & valid)
    fp=len(selected-valid)
    fn=len(valid-selected)
    return dict(selected=len(selected),tp=tp,fp=fp,fn=fn,
                q_selected_by_signs=q_scalar in selected,
                signed_intermediates=len(signed),eligible=len(eligible),
                selector_precision=tp/len(selected) if selected else 0,
                selector_rate=len(selected)/len(eligible))


def run(panel):
    p,a,b,r,n=panel
    g,base,q,scan,qscan,rejected,q_rejected=select(p,a,b,n)
    assert q not in base
    pair_ops=Field(p)
    pairs={}
    for i,j in itertools.combinations(range(n),2):
        c=add(base[i],base[j],a,pair_ops)
        pairs.setdefault(c,[]).append((1<<i)|(1<<j))
    audit=Field(p)
    excluded={None,*base}
    valid_points=set()
    excluded_subsets=0
    for ids in itertools.combinations(range(n),6):
        x=None
        for j in ids:
            x=add(x,base[j],a,audit)
        if x in excluded:
            excluded_subsets+=1
        else:
            valid_points.add(x)
    mapping,map_ops=scalar_map(g,a,p,r)
    valid={mapping[x] for x in valid_points}
    pair_scalars={mapping[x] for x in pairs}
    base_scalars={mapping[x] for x in base}
    selector=signed_selector(pair_scalars,base_scalars,valid,mapping[q],r)
    m_nodes=sorted({c[0] for c in pairs if c is not None})
    translate=Field(p)
    translated=[add(q,neg(c,translate),a,translate) for c in pairs]
    roots=sorted({z[0] for z in translated if z is not None})
    ps,ps_ops=polynomial(m_nodes,p)
    fq,fq_ops=polynomial(roots,p)
    assert len(ps)==len(m_nodes)+1 and ps[-1]==1
    assert len(fq)==len(roots)+1 and fq[-1]==1
    grid,eval_ops=values(m_nodes,roots,a,b,p)
    m=len(m_nodes);d=m*m
    matvec=Field(p)
    v=[(i+1)%p for i in range(d)]
    assert all(v)
    output=[matvec.mul(h,t) for h,t in zip(grid,v)]
    assert len(output)==d
    zero=sum(h==0 for h in grid)
    one=sum(h==1 for h in grid)
    distinct=len(set(grid))
    assert bool(zero)==selector['q_selected_by_signs']
    p_num=len(valid);p_den=r-1-n;p_rel=p_num/p_den
    cold=sum(f.row()['fp'] for f in (scan,qscan,pair_ops,translate,ps_ops,fq_ops,eval_ops,matvec))
    return dict(p=p,a=a,b=b,r=r,n=n,q=q,q_valid=mapping[q] in valid,
        pair_full=len(pairs),pair_x=m,pair_zero=int(None in pairs),
        translated_x=len(roots),translated_zero=sum(z is None for z in translated),
        six_subsets=math.comb(n,6),six_excluded_subsets=excluded_subsets,
        six_support=p_num,six_support_sha256=digest_points(valid_points),
        p_rel_num=p_num,p_rel_den=p_den,p_rel=p_rel,
        selector=selector,q_selected=bool(zero),q_zero_cells=zero,
        q_one_cells=one,q_distinct_eigenvalues=distinct,
        quotient_dimension=d,one_matvec_fp=matvec.row()['fp'],
        one_matvec_peak_words=d,optimistic_n_success_matvec_fp=n*d/p_rel,
        optimistic_matvec_over_sqrt_r=n*d/p_rel/math.sqrt(r),
        measured_cold_fp=cold,measured_n_success_fp=n*cold/p_rel,
        measured_fp_over_sqrt_r=n*cold/p_rel/math.sqrt(r),
        base_rejections=rejected,target_rejections=q_rejected,
        scan_ops=scan.row(),target_scan_ops=qscan.row(),pair_ops=pair_ops.row(),
        translation_ops=translate.row(),ps_ops=ps_ops.row(),fq_ops=fq_ops.row(),
        evaluation_ops=eval_ops.row(),matvec_ops=matvec.row(),
        six_support_audit_ops_not_charged=audit.row(),
        scalar_map_audit_ops_not_charged=map_ops.row(),
        peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


if __name__=='__main__':
    for panel in PANEL:
        print(json.dumps(run(panel),sort_keys=True),flush=True)
