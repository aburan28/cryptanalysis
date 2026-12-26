#!/usr/bin/env python3
"""Independent affine replay of all fresh-seed B256 payloads and rho answers."""
import json
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'m31-metal-four-sum'))
from independent_check import G,mul
from verify import check_known

manifest=json.loads((HERE/'CONFIRM_MANIFEST.json').read_text())
rows=[json.loads(x) for x in (HERE/'CONFIRM_RAW.jsonl').read_text().splitlines()]
assert len(rows)==30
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
    else:
        assert row['arm']=='rho'
        scalar=row['metrics']['recovered']
        assert mul(scalar,G)==tuple(row['Q'])
    blocks.setdefault((row['target'],row['seed_index']),{})[row['arm']]=scalar
assert len(blocks)==15
for key,pair in blocks.items():
    assert set(pair)=={'B256','rho'} and pair['B256']==pair['rho'],key
print(json.dumps({'arms':30,'matched_pairs':15,'independent_public_group_checks':30,
                  'knownlog_payload_replays':15,'status':'pass'}))
