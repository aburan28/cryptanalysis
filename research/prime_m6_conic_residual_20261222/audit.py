#!/usr/bin/env python3
"""Independent affine-law replay of frozen conic trial outcomes."""
import csv
import hashlib
import importlib.util
import json
from collections import Counter
from pathlib import Path

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('probe',HERE/'probe.py')
probe=importlib.util.module_from_spec(spec)
spec.loader.exec_module(probe)


def H(s,n):
    return int(hashlib.sha256(s.encode()).hexdigest(),16)%n


def sum_points(A,B,a,p):
    if A is None:return B
    if B is None:return A
    x,y=A;u,v=B
    if x==u and (y+v)%p==0:return None
    if x==u:
        slope=(3*x*x+a)*pow(2*y,-1,p)%p
    else:
        slope=(v-y)*pow(u-x,-1,p)%p
    X=(slope*slope-x-u)%p
    return X,(slope*(x-X)-y)%p


def times(k,P,a,p):
    R=None
    while k:
        if k%2:R=sum_points(R,P,a,p)
        P=sum_points(P,P,a,p)
        k//=2
    return R


def negate(P,p):
    return None if P is None else (P[0],(-P[1])%p)


def main():
    rawpath=HERE/'raw.json'
    freeze=json.loads((HERE/'OUTPUT_FREEZE.json').read_text())
    assert hashlib.sha256(rawpath.read_bytes()).hexdigest()==freeze['raw_sha256']
    summary=[]
    with (HERE/'audit-trials.tsv').open('w',newline='') as fp:
        writer=csv.writer(fp,delimiter='\t')
        writer.writerow(['p','trial','shift','base_indices','status','residual','expected','hit','conic_M','conic_A','conic_I','direct_M','direct_A','direct_I'])
        for row in json.loads(rawpath.read_text()):
            p,a,b,r,B=(row[k] for k in ('p','a','b','r','B'))
            sq={}
            for y in range(p):sq.setdefault(y*y%p,[]).append(y)
            pts=[(x,y) for x in range(p) for y in sq.get((x*x*x+a*x+b)%p,[])]
            assert len(pts)+1==r
            base=[]; seen=set()
            for P in pts:
                if P[0] not in seen:base.append(P);seen.add(P[0])
                if len(base)==B:break
            base_set=set(base)
            root_table=probe.roots_table(p)
            Q=tuple(row['target']);G=tuple(row['generator'])
            assert times(row['rho_log'],G,a,p)==Q
            outcomes=Counter();hits=0;ops=Counter();direct_ops=Counter()
            for i in range(row['trial_count']):
                u=H(f'source/{p}/{i}',r)
                T=sum_points(Q,times(u,G,a,p),a,p)
                ids=sorted(range(B),key=lambda j:H(f'tuple/{p}/{i}/{j}',1<<256))[:4]
                fixed=[T]+[base[j] for j in ids]
                S=None
                for P in fixed:S=sum_points(S,P,a,p)
                expected=negate(S,p)
                direct_field=probe.Field(p)
                direct_sum=None
                for P in fixed:direct_sum=probe.add(direct_sum,P,a,direct_field)
                assert negate(direct_sum,p)==expected
                direct_ops.update(direct_field.c)
                field=probe.Field(p)
                got,status=probe.conic_residual(fixed,a,b,field,root_table)
                outcomes[status]+=1
                if status=='ok':
                    assert got==expected,(p,i,got,expected)
                    assert (got[1]*got[1]-got[0]**3-a*got[0]-b)%p==0
                hit=status=='ok' and got in base_set
                hits+=hit
                ops.update(field.c)
                writer.writerow([p,i,u,','.join(map(str,ids)),status,str(got),str(expected),int(hit),field.c['M'],field.c['A'],field.c['I'],direct_field.c['M'],direct_field.c['A'],direct_field.c['I']])
            assert dict(outcomes)==row['outcomes'],(p,outcomes,row['outcomes'])
            assert hits==row['successes'],(p,hits,row['successes'])
            summary.append(dict(p=p,validated=row['trial_count'],hits=hits,outcomes=dict(outcomes),conic_only_ops=dict(ops),direct_only_ops=dict(direct_ops),rho_log_verified=row['rho_log']))
    (HERE/'audit-summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary))


if __name__=='__main__':main()
