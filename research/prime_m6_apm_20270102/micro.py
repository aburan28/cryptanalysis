"""Optimistic counted one-/two-swap six-minor relation screen."""

import hashlib
import itertools
import json
import math
from pathlib import Path

from control_micro import Curve, total

HERE=Path(__file__).resolve().parent
PANEL=json.loads((HERE/'PANEL.json').read_text())


def digest(s):
    return int.from_bytes(hashlib.sha256(s.encode()).digest(),'big')


def source(E,row,i,seen):
    t=0
    while True:
        n=digest(f'apm-v1|target|{row["name"]}|{i}|{t}')
        x=n%E.p
        y=E.sqrt(E.rhs(x));t+=1
        if y is None or y==0:continue
        P=(x,y if n&1==0 else E.subf(0,y))
        R=E.scale(row['h'],P)
        if R is None or R in seen:continue
        seen.add(R)
        return R,t


def base_points(E,row):
    base=[];seen=set();x=0;rejected=0
    while len(base)<row['B']:
        y=E.sqrt(E.rhs(x))
        if y is None or y==0:rejected+=1
        else:
            P=E.scale(row['h'],(x,min(y,E.p-y)))
            if P is None or P in seen:rejected+=1
            else:base.append(P);seen.add(P)
        x+=1
    return base,x,rejected


def table(E,base,swaps):
    B=len(base);S=None
    for P in base[:6]:S=E.add(S,P)
    out={}
    if swaps==1:
        for t in range(6):
            core=E.add(S,E.neg(base[t]))
            for j in range(6,B):
                Q=E.add(core,base[j])
                ids=tuple(i for i in range(6) if i!=t)+(j,)
                out.setdefault(Q,[]).append(ids)
    else:
        pairs={(j,k):E.add(base[j],base[k])
               for j,k in itertools.combinations(range(6,B),2)}
        for t,u in itertools.combinations(range(6),2):
            core=E.add(E.add(S,E.neg(base[t])),E.neg(base[u]))
            for (j,k),pair in pairs.items():
                Q=E.add(core,pair)
                ids=tuple(i for i in range(6) if i not in (t,u))+(j,k)
                out.setdefault(Q,[]).append(ids)
    return out


def rank_mod(rows,r):
    if not rows:return 0
    A=[[v%r for v in row] for row in rows]
    rank=0
    for col in range(len(A[0])):
        q=next((i for i in range(rank,len(A)) if A[i][col]),None)
        if q is None:continue
        A[rank],A[q]=A[q],A[rank]
        iv=pow(A[rank][col],-1,r)
        A[rank]=[v*iv%r for v in A[rank]]
        for i in range(len(A)):
            if i!=rank and A[i][col]:
                z=A[i][col]
                A[i]=[(v-z*w)%r for v,w in zip(A[i],A[rank])]
        rank+=1
    return rank


def coefficient(ids,B,target_multiplier):
    row=[0]*(B+1)
    for i in ids:row[i]=1
    row[-1]=-target_multiplier
    return row


def scan(E,base,G,R,lookup,blinds,r):
    E.c.clear();hits=[];Q=R;index_matches=0
    step=E.add(G,R)
    for u in range(blinds):
        witnesses=lookup.get(Q,())
        if witnesses:
            ids=witnesses[0]
            S=None
            for i in ids:S=E.add(S,base[i])
            assert S==Q and len(ids)==len(set(ids))==6
            hits.append({'u':u,'ids':ids,'multiplicity':len(witnesses)})
            index_matches+=len(witnesses)
        if u+1<blinds:Q=E.add(Q,step)
    rows=[coefficient(h['ids'],len(base),1+h['u']) for h in hits]
    native_rank=rank_mod(rows,r)
    target_identifiable=rank_mod(rows+[[0]*len(base)+[1]],r)==native_rank
    return {'cost':E.cost(),'hits':hits,'native_rank':native_rank,
            'target_identifiable':target_identifiable,'total_index_matches':index_matches,
            'lookup_probes':blinds}


def one(row):
    E=Curve(row['p'],row['a'],row['b']);G=(row['gx'],row['gy'])
    assert E.on_curve(G) and E.scale(row['r'],G) is None
    E.c.clear();base,scanned,rejected=base_points(E,row)
    base_cost=E.cost()
    lookups=[];setup=[]
    for swaps in (1,2):
        C=Curve(row['p'],row['a'],row['b'])
        lookups.append(table(C,base,swaps))
        setup.append(C.cost())
    seen=set();records=[];blinds=PANEL['blinds_per_target']
    for i in range(PANEL['natural_source_cost_samples']):
        E.c.clear();R,tries=source(E,row,i,seen);source_cost=E.cost()
        arms=[]
        for lookup in lookups:
            C=Curve(row['p'],row['a'],row['b'])
            arms.append(scan(C,base,G,R,lookup,blinds,row['r']))
        records.append({'target':R,'source_attempts':tries,'source_cost':source_cost,
                        'arms':arms})
    summaries=[]
    for q,lookup in enumerate(lookups):
        support=len(lookup);p=support/row['r']
        mean=sum(total(rec['arms'][q]['cost']) for rec in records)/len(records)/blinds
        common=total(base_cost)+sum(total(rec['source_cost']) for rec in records)/len(records)
        cold=common+total(setup[q])
        summaries.append({'swaps':q+1,'candidate_count':sum(map(len,lookup.values())),
                          'support_size':support,'p_exact':p,
                          'observed_hit_blinds':sum(len(rec['arms'][q]['hits']) for rec in records),
                          'trials':len(records)*blinds,
                          'mean_fp_trial':mean,'cold_setup_fp':cold,
                          'one_hit_ratio':(cold+mean/p)/math.sqrt(row['r']),
                          'B_relation_gate_ratio':mean*row['B']/p/math.sqrt(row['r']),
                          'targets_with_hits':sum(bool(rec['arms'][q]['hits']) for rec in records),
                          'max_native_rank':max(rec['arms'][q]['native_rank'] for rec in records),
                          'target_identified':sum(rec['arms'][q]['target_identifiable'] for rec in records),
                          'max_multiplicity':max(map(len,lookup.values())),
                          'peak_points_upper':4*row['B']+2*sum(map(len,lookup.values()))+32,
                          'setup_cost':setup[q]})
    return {'name':row['name'],'p':row['p'],'r':row['r'],'B':row['B'],
            'base':base,'base_scanned':scanned,'base_rejected':rejected,
            'base_cost':base_cost,'arms':summaries,'records':records}


def main():
    print(json.dumps({'schema':'apm-micro-v1','curves':[one(r) for r in PANEL['curves']]},indent=2,sort_keys=True))


if __name__=='__main__':main()
