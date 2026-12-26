#!/usr/bin/env python3
"""Independent first-hit-prefix replay of all cold candidate recoveries."""
from __future__ import annotations
from itertools import combinations_with_replacement
from pathlib import Path
import hashlib
import json
from audit import plus, times, point, digest

HERE=Path(__file__).parent
CAP=20000


def six_support(ss,r):
    return {sum(ss[i] for i in ids)%r for ids in combinations_with_replacement(range(len(ss)),6)}


def triple_support(ss,r):
    return {sum(ss[i] for i in ids)%r for ids in combinations_with_replacement(range(len(ss)),3)}


def verify(row,record,control):
    p,a,b,r,N,L=(row[k] for k in ('p','a','b','r','N','L'))
    arm,i=record['arm'],record['target_index']
    assert record['p']==p and record['r']==r and 0<=i<4 and arm in ('blocks','paired')
    Q=point(row['targets'][i]);G=point(row['G'])
    assert point(record['Q'])==Q and point(control['Q'])==Q
    truth=control['bsgs']['log']
    assert control['rho32']['log']==truth and times(truth,G,a,p)==Q
    ss=[v for block in row['block_scalars'] for v in block] if arm=='blocks' else row['paired_scalars']
    S=six_support(ss,r);T=triple_support(ss,r)
    assert len(ss)==N and record['table_entries']==len(T)
    expected_insertions=10*(3*L-2) if arm=='blocks' else (N*(N+1)*(N+2))//6
    assert record['table_insertions']==expected_insertions
    assert record['status']=='solved' and 1<=record['probes']<=CAP
    assert record['first_hit_index']==record['probes']-1
    assert record['mask_sha256_calls']==record['probes']
    assert record['probes']<=record['hash_lookups']<=record['probes']*len(T)
    assert record['total_fp_ops']==sum(sum(record[k].values()) for k in ('base_ops','table_ops','source_ops','query_ops'))
    assert record['root_recovery_ops']==record['linear_algebra_ops']==record['descent_ops']==0
    for j in range(record['probes']):
        u=int.from_bytes(digest('mask',p,a,b,i,j),'big')%(r-1)
        if j<256:assert u==row['masks'][i][j]
        hit=(truth+u)%r in S
        assert hit==(j==record['probes']-1)
    assert record['u']==u
    assert (record['first'] in T and record['second'] in T)
    assert record['log']==truth==(record['first']+record['second']-u)%r
    assert plus(Q,times(u,G,a,p),a,p)==point(record['R'])
    assert times(record['first']+record['second'],G,a,p)==point(record['R'])
    assert times(record['log'],G,a,p)==Q
    wrong=(record['log']+1)%r
    assert times(wrong,G,a,p)!=Q
    return {'p':p,'arm':arm,'target_index':i,'probes':record['probes'],
            'failed_prefix':record['probes']-1,'Fp_ops':record['total_fp_ops'],
            'wrong_log_rejected':True}


def main():
    rows=json.loads((HERE/'selection.json').read_text())['selection']
    records=json.loads((HERE/'cold-candidate-controls.json').read_text())
    controls=json.loads((HERE/'controls.json').read_text())
    assert len(records)==32 and len(controls)==16
    record_map={(x['p'],x['target_index'],x['arm']):x for x in records}
    control_map={(x['p'],x['target_index']):x for x in controls}
    assert len(record_map)==32 and len(control_map)==16
    audited=[]
    for row in rows:
        for i in range(4):
            for arm in ('blocks','paired'):
                audited.append(verify(row,record_map[row['p'],i,arm],control_map[row['p'],i]))
    result={'schema':'progression-block-cold-independent-replay/v1','audited':audited,
            'arm_target_solves':len(audited),'failed_prefix_probes':sum(x['failed_prefix'] for x in audited),
            'wrong_log_rejections':sum(x['wrong_log_rejected'] for x in audited)}
    (HERE/'cold-audit.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:result[k] for k in ('arm_target_solves','failed_prefix_probes','wrong_log_rejections')}))


if __name__=='__main__':main()
