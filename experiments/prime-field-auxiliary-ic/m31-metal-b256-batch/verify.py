#!/usr/bin/env python3
"""Independent affine answers for the two public M31 factor-base sizes."""
import json
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'m31-metal-four-sum'))
from independent_check import G,mul

manifest=json.loads((HERE/'MANIFEST.json').read_text())
rows=[json.loads(x) for x in (HERE/'RAW.jsonl').read_text().splitlines()]
assert len(rows)==30
pairs={}
for row in rows:
    assert row['returncode']==0 and not row['timeout']
    out=json.loads(row['stdout'])
    assert out['status']=='solved' and out['Q']==row['Q']
    assert out['seed']==row['seed']==manifest['seeds'][row['seed_index']]
    assert out['bitmap_bits']==row['bitmap_bits']
    assert out['use_coarse']==row['use_coarse']
    assert out['columns']==row['columns']
    assert mul(out['scalar'],G)==tuple(row['Q'])
    pairs.setdefault((row['target'],row['seed_index']),{})[row['arm']]=out
assert len(pairs)==15
for key,pair in pairs.items():
    assert set(pair)=={'B195','B256'},key
    assert pair['B195']['scalar']==pair['B256']['scalar'],key
admission=[json.loads(x) for x in (HERE/'ADMISSION.jsonl').read_text().splitlines()]
assert len(admission)==2
for row in admission:
    assert row['returncode']==0
    out=json.loads(row['stdout'])
    assert out['columns']==row['columns']
    assert mul(out['scalar'],G)==tuple(out['Q'])
print(json.dumps({'arms':30,'blocks':15,'independent_public_group_checks':32,
                  'matched_answers':15,'status':'pass'}))
