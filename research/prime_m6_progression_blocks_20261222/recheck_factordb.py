#!/usr/bin/env python3
"""Read FactorDB again before reporting field/order status."""
import json
import subprocess
from pathlib import Path
from datetime import datetime, timezone

HERE=Path(__file__).parent
rows=json.loads((HERE/'selection.json').read_text())['selection']
ns=[]
for row in rows: ns.extend((row['p'],row['r']))
ns.append(17)
out=[]
for n in ns:
    data=json.loads(subprocess.check_output(['curl','-fsS','--max-time','20',
        f'https://factordb.com/api?query={n}'],text=True))
    out.append({'n':n,'fid':data['id'],'status':data['status'],
                'factors':data.get('factors',[])})
assert all(x['status']=='P' and x['fid']==x['n'] for x in out)
result={'fetched_utc':datetime.now(timezone.utc).isoformat(),
        'endpoint':'https://factordb.com/api','records':out}
(HERE/'factordb-recheck.json').write_text(json.dumps(result,indent=2)+'\n')
print(result['fetched_utc'],[(x['n'],x['fid'],x['status']) for x in out])
