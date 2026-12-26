#!/usr/bin/env python3
"""Bind batched-residual run directories to their immutable clyde-frog prefix."""
import argparse,datetime,hashlib,json
from pathlib import Path
def sha256(path):
 d=hashlib.sha256()
 with path.open('rb') as h:
  for chunk in iter(lambda:h.read(1<<20),b''):d.update(chunk)
 return d.hexdigest()
def main():
 p=argparse.ArgumentParser();p.add_argument('runs',type=Path,nargs='+');p.add_argument('remote');p.add_argument('--out',type=Path,required=True);a=p.parse_args();files=[]
 for run in a.runs:
  for path in sorted(x for x in run.rglob('*') if x.is_file()):
   rel=path.relative_to(run).as_posix();files.append({'run':run.name,'path':rel,'bytes':path.stat().st_size,'sha256':sha256(path),'location':f"{a.remote.rstrip('/')}/{run.name}/{rel}"})
 manifest={'schema':'reciprocal-rref-arithmetic-artifacts/v1','created_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'runs':[str(r) for r in a.runs],'remote':a.remote.rstrip('/'),'protocol':'research/reciprocal_rref_arithmetic_20261226/PROTOCOL.md','seeds':'research/reciprocal_rref_arithmetic_20261226/SEEDS.json','claim_status':'[pcc:unverified]','files':files};a.out.write_text(json.dumps(manifest,indent=2,sort_keys=True)+'\n');print(json.dumps({'files':len(files),'bytes':sum(x['bytes'] for x in files)}))
if __name__=='__main__':main()
