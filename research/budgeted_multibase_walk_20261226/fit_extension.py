#!/usr/bin/env python3
"""Analyze the frozen post-selection B8 extension without altering original rows."""
import argparse,hashlib,json
from collections import defaultdict
from pathlib import Path
from fit_results import admitted,charged,fit,paired,process_clean
ORIGINAL_SHA256='b0d1c45a30bc2db579fe5b9e1ea28247ab789854749f25f14ab12d22db510391'
def main():
 p=argparse.ArgumentParser();p.add_argument('original',type=Path);p.add_argument('extension',type=Path);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
 if hashlib.sha256(a.original.read_bytes()).hexdigest()!=ORIGINAL_SHA256:raise SystemExit('original result hash changed')
 original=json.loads(a.original.read_text());rows=[]
 with (a.extension/'rows.jsonl').open() as h:
  for line in h:
   raw=json.loads(line);run=raw['runs'][0];row=run['report'];row['timed_out']=run['timed_out'];row['clean_process']=process_clean(raw);row['repeatable']=raw.get('mathematical_json_equal');row['replay_repeatable']=raw.get('replay_json_equal');row['admitted']=admitted(row);rows.append(row)
 assert len(rows)==24
 for row in rows:
  assert charged(row['work'])==row['complete_work'];assert charged(row['work'],0)==row['work_sensitivity_0'] and charged(row['work'],32)==row['work_sensitivity_32'];assert charged(row['null_work'])==row['null_analysis_work'];assert row['max_extra_terms']<=row['base_budget'];assert row['total_steps']==row['natural_steps']+row['base_steps'];assert row['base_steps']==(min(row['total_steps']//row['base_period'],row['base_budget']) if row['base_period'] else 0)
 by={arm:{(r['bits'],r['seed']):r for r in rows if r['arm']==arm and r['admitted']} for arm in ['d0','b8']};keys=sorted(set(by['d0'])&set(by['b8']));comparison=paired([(by['b8'][k]['complete_work'],by['d0'][k]['complete_work']) for k in keys]);d0_work=sum(by['d0'][k]['complete_work'] for k in keys);b8_work=sum(by['b8'][k]['complete_work'] for k in keys)
 points=defaultdict(list)
 for row in rows:
  if row['admitted']:points[row['arm']].append((row['b'],row['complete_work']))
 extension_fits={arm:fit(v) for arm,v in points.items()};combined_points=defaultdict(list)
 for row in original['rows']+rows:
  if row['admitted'] and row['arm'] in ['d0','b8']:combined_points[row['arm']].append((row['b'],row['complete_work']))
 combined_fits={arm:fit(v) for arm,v in combined_points.items()}
 result={'schema':'budgeted-multibase-extension-fit/v1','claim_status':'[pcc:unverified]','original_sha256':ORIGINAL_SHA256,'cells':24,'admitted_cells':sum(r['admitted'] for r in rows),'admitted_rungs':{arm:sorted({r['bits'] for r in rows if r['arm']==arm and r['admitted']}) for arm in ['d0','b8']},'extension_fits':extension_fits,'combined_fits':combined_fits,'b8_vs_d0':comparison,'aggregate':{'pairs':len(keys),'d0_work':d0_work,'b8_work':b8_work,'ratio':b8_work/d0_work if d0_work else None,'confirmatory_improvement':b8_work<d0_work},'rows':rows}
 a.out.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n');lines=['# B8 confirmatory extension results','','All outcomes are `[pcc:unverified]`. Original rows are unchanged.','',f"Extension aggregate B8/D0: {result['aggregate']['ratio']} ({b8_work}/{d0_work}); improvement={result['aggregate']['confirmatory_improvement']}.",'', '| bits | seed | arm | B | rank | work | partials | extra | admitted |','|---:|---:|---|---:|---:|---:|---:|---:|---|']
 for r in sorted(rows,key=lambda x:(x['bits'],x['seed'],x['arm'])):lines.append(f"| {r['bits']} | {r['seed']} | {r['arm']} | {r['b']} | {r['rank']} | {r['complete_work']} | {r['natural_partials']} | {r['total_extra_terms']} | {r['admitted']} |")
 a.out.with_suffix('.md').write_text('\n'.join(lines)+'\n');print(json.dumps({k:result[k] for k in ['admitted_rungs','extension_fits','combined_fits','b8_vs_d0','aggregate']},indent=2))
if __name__=='__main__':main()
