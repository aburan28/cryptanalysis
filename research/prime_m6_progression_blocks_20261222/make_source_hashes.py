#!/usr/bin/env python3
"""Pin exact source, protocol, report, and raw artifact bytes for this cycle."""
import hashlib
import json
from pathlib import Path

HERE=Path(__file__).parent
ROOT=HERE.parents[1]
paths=sorted(p for p in HERE.iterdir() if p.is_file() and p.name!='source-hashes.json')
paths+=sorted((ROOT/'benchmarks'/'records').glob('*prime-m6-progression*.json'))
rows=[]
for p in paths:
    data=p.read_bytes()
    rows.append({'path':str(p.relative_to(ROOT)),'sha256':hashlib.sha256(data).hexdigest(),
                 'bytes':len(data)})
out={'schema':'prime-m6-progression-source-hashes/v1','files':rows}
(HERE/'source-hashes.json').write_text(json.dumps(out,indent=2)+'\n')
print(len(rows),'files pinned')
