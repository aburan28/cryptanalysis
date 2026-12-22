#!/usr/bin/env python3
"""Cold first-hit correctness control on natural coordinate-only targets."""
from __future__ import annotations
from itertools import combinations_with_replacement
from pathlib import Path
import hashlib
import json
import resource
import sys
from probe_blocks import Curve, tup, query, total, addv

HERE=Path(__file__).parent
DOMAIN=b'prime-m6-progression-blocks-v1'
CAP=20000


def source_mask(row,i,j):
    msg=DOMAIN+b'|mask|'+f"{row['p']}|{row['a']}|{row['b']}|{i}|{j}".encode()
    return int.from_bytes(hashlib.sha256(msg).digest(),'big')%(row['r']-1)


def fresh_table(row,arm):
    p,a,r,N,L=row['p'],row['a'],row['r'],row['N'],row['L']
    G=tup(row['G']);c=Curve(p,a)
    if arm=='blocks':
        base=[]
        for ss in row['block_scalars']:
            P=c.mul(ss[0],G);base.append(P)
            for _ in ss[1:]:
                P=c.add(P,G);base.append(P)
        assert base==[tup(P) for P in row['structured_base']]
    else:
        base=[c.mul(s,G) for s in row['paired_scalars']]
        assert base==[tup(P) for P in row['paired_base']]
    base_ops=c.counts();c=Curve(p,a);table={};insertions=0
    if arm=='blocks':
        starts=[ss[0] for ss in row['block_scalars']]
        for ids in combinations_with_replacement(range(3),3):
            s=sum(starts[i] for i in ids)%r
            P=c.mul(s,G)
            for t in range(3*(L-1)+1):
                table.setdefault(P,(s+t)%r);insertions+=1
                if t<3*(L-1):P=c.add(P,G)
    else:
        pairs={(i,j):c.add(base[i],base[j]) for i in range(N) for j in range(i,N)}
        for i in range(N):
            for j in range(i,N):
                for k in range(j,N):
                    P=c.add(pairs[i,j],base[k])
                    s=(row['paired_scalars'][i]+row['paired_scalars'][j]+row['paired_scalars'][k])%r
                    table.setdefault(P,s);insertions+=1
    return table,base_ops,c.counts(),insertions


def solve(row,arm,i):
    G=tup(row['G']);Q=tup(row['targets'][i]);p,a=row['p'],row['a']
    table,base_ops,table_ops,insertions=fresh_table(row,arm)
    source_ops={'M':0,'S':0,'A':0,'I':0}
    query_ops={'M':0,'S':0,'A':0,'I':0}
    lookups=0
    for j in range(CAP):
        u=source_mask(row,i,j)
        if j<256:assert u==row['masks'][i][j]
        c=Curve(p,a)
        R=c.add(Q,c.mul(u,G))
        source_ops=addv(source_ops,c.counts())
        result=query(row,table,Q,u,R)
        query_ops=addv(query_ops,result['ops'])
        lookups+=result['lookups']
        if result['hit']:
            return {'p':p,'r':row['r'],'arm':arm,'target_index':i,'Q':Q,
                    'status':'solved','first_hit_index':j,'probes':j+1,'log':result['log'],
                    'u':u,'R':R,'first':result['first'],'second':result['second'],
                    'base_ops':base_ops,'table_ops':table_ops,'source_ops':source_ops,
                    'query_ops':query_ops,'total_fp_ops':sum(map(total,(base_ops,table_ops,source_ops,query_ops))),
                    'hash_lookups':lookups,'mask_sha256_calls':j+1,
                    'table_insertions':insertions,'table_entries':len(table),
                    'root_recovery_ops':0,'linear_algebra_ops':0,'descent_ops':0,
                    'peak_rss_bytes':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*(1024 if sys.platform.startswith('linux') else 1)}
    return {'p':p,'r':row['r'],'arm':arm,'target_index':i,'Q':Q,'status':'censored',
            'probes':CAP,'log':None,'base_ops':base_ops,'table_ops':table_ops,
            'source_ops':source_ops,'query_ops':query_ops,
            'total_fp_ops':sum(map(total,(base_ops,table_ops,source_ops,query_ops))),
            'hash_lookups':lookups,'mask_sha256_calls':CAP,'table_insertions':insertions,
            'table_entries':len(table),'root_recovery_ops':0,'linear_algebra_ops':0,
            'descent_ops':0,'peak_rss_bytes':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*(1024 if sys.platform.startswith('linux') else 1)}


def main():
    rows=json.loads((HERE/'selection.json').read_text())['selection']
    out=[]
    for row in rows:
        for i in range(4):
            for arm in ('blocks','paired'):
                x=solve(row,arm,i);out.append(x)
                (HERE/'cold-candidate-progress.json').write_text(json.dumps(out,indent=2)+'\n')
                print(json.dumps({k:x[k] for k in ('p','arm','target_index','status','probes','total_fp_ops')}),flush=True)
    (HERE/'cold-candidate-controls.json').write_text(json.dumps(out,indent=2)+'\n')


if __name__=='__main__':main()
