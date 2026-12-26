#!/usr/bin/env python3
"""Independent affine replay of B256, batched BSGS, and rho answers."""
import json
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'m31-metal-four-sum'))
from independent_check import G,mul
from verify import check_known

manifest=json.loads((HERE/'BSGS_MANIFEST.json').read_text())
rows=[json.loads(x) for x in (HERE/'BSGS_RAW.jsonl').read_text().splitlines()]
assert len(rows)==45
blocks={}
for row in rows:
    assert row['returncode']==0 and not row['timeout']
    assert row['seed']==manifest['seeds'][row['seed_index']]
    if row['arm']=='B256':
        out=json.loads(row['stdout'])
        assert out['basis_seed']==row['seed'] and out['columns']==256
        assert out['Q']==row['Q']
        check_known(out)
        scalar=out['scalar']
    elif row['arm']=='bsgs':
        out=json.loads(row['stdout'])
        assert out['status']=='solved' and out['Q']==row['Q']
        i,j=out['giant_index'],out['baby_index']
        assert 0<=i<46342 and 0<=j<46342
        assert out['scalar']==(i*46342+j)%2_147_505_293
        scalar=out['scalar']
        assert mul(scalar,G)==tuple(row['Q'])
    else:
        assert row['arm']=='rho'
        scalar=row['metrics']['recovered']
        assert mul(scalar,G)==tuple(row['Q'])
    blocks.setdefault((row['target'],row['seed_index']),{})[row['arm']]=scalar
assert len(blocks)==15
for key,pair in blocks.items():
    assert set(pair)=={'B256','bsgs','rho'} and len(set(pair.values()))==1,key
print(json.dumps({'arms':45,'matched_blocks':15,'independent_public_group_checks':45,
                  'knownlog_payload_replays':15,'status':'pass'}))
