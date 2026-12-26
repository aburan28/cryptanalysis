#!/usr/bin/env python3
"""Admission-controlled analysis for exact independent-replay accounting."""
import argparse,hashlib,json,math
from collections import defaultdict
from pathlib import Path
CAP=100_000_000
REFERENCE_D0_SHA256='863ad16266bfb518e5b89de665e1ab2fa21e48b0ac4468e250d689c4ca688914'
PREVIOUS_PRIMED_SHA256='7a763cfb7a5f9e7ab816905f0aee225087636ae77d2a67ab8a6e1097f15ff7bf'
def process_clean(raw):
 return len(raw.get('runs',[]))==2 and all(r.get('exit_code')==0 and r.get('timed_out') is False and r.get('report') is not None for r in raw['runs'])
def admitted(row):
 p=row.get('replay') or {};w=row.get('complete_work');iw=row.get('independent_replay_work') or {}
 return row.get('complete') is True and row.get('clean_process') is True and row.get('repeatable') is True and row.get('replay_repeatable') is True and row.get('timed_out') is False and type(w) is int and 0<w<=CAP and row.get('rank')==row.get('b',0)+1 and row.get('correct') is True and row.get('failed_replay')==0 and row.get('failed_partial_replay')==0 and type(iw.get('fp_inv')) is int and charged(iw)>0 and p.get('failed')==0 and p.get('partials_failed')==0 and p.get('target_replayed') is True and p.get('replayed')==p.get('relations') and p.get('partials_replayed')==p.get('partials') and p.get('extra_terms')==row.get('total_extra_terms') and p.get('extra_terms_replayed')==row.get('total_extra_terms')
def fit(points):
 points=[(b,w) for b,w in points if b>1 and w>0]
 if len({b for b,_ in points})<2:return None
 xs=[math.log(b) for b,_ in points];ys=[math.log(w) for _,w in points];mx=sum(xs)/len(xs);my=sum(ys)/len(ys);den=sum((x-mx)**2 for x in xs);slope=sum((x-mx)*(y-my) for x,y in zip(xs,ys))/den;intercept=my-slope*mx;rss=sum((y-intercept-slope*x)**2 for x,y in zip(xs,ys));return {'exponent':slope,'intercept':intercept,'rss':rss,'samples':len(points),'distinct_b':len({b for b,_ in points}),'subquadratic':slope<2}
def median(v):
 v=sorted(v);n=len(v)
 if not n:return None
 return v[n//2] if n%2 else (v[n//2-1]+v[n//2])/2
def paired(pairs):
 pairs=[(c,r) for c,r in pairs if c>0 and r>0];ratios=[c/r for c,r in pairs];wins=sum(c<r for c,r in pairs);losses=sum(c>r for c,r in pairs);ties=sum(c==r for c,r in pairs);n=wins+losses;k=min(wins,losses);p=min(1.0,2*sum(math.comb(n,i) for i in range(k+1))/2**n) if n else None
 return {'pairs':len(pairs),'candidate_lower':wins,'candidate_higher':losses,'ties':ties,'median_ratio':median(ratios),'min_ratio':min(ratios) if ratios else None,'max_ratio':max(ratios) if ratios else None,'two_sided_sign_p':p}
def charged(w,inv=16):return sum(w.values())+(inv-1)*w['fp_inv']
def added(a,b):return {k:a[k]+b[k] for k in a}
def visuals(result,out):
 arms=['d0','p4','p8'];maximum=max(result['accounting_by_arm'][a]['corrected_work'] for a in arms);bars=[]
 for i,a in enumerate(arms):
  v=result['accounting_by_arm'][a];producer=180*v['producer_work']/maximum;replay=180*v['independent_replay_work']/maximum;x=90+i*240;bars.extend([f'<rect x="{x}" y="{240-producer}" width="100" height="{producer}" fill="#3568a8"/>',f'<rect x="{x}" y="{240-producer-replay}" width="100" height="{replay}" fill="#d97706"/>',f'<text x="{x+50}" y="265" text-anchor="middle">{a}</text>',f'<text x="{x+50}" y="{230-producer-replay}" text-anchor="middle">{v["corrected_work"]}</text>'])
 out.with_suffix('.svg').write_text(f'<svg xmlns="http://www.w3.org/2000/svg" width="850" height="340"><rect width="100%" height="100%" fill="white"/><text x="30" y="35" font-family="sans-serif" font-size="20">Corrected complete work: producer (blue) + independent replay (orange)</text><line x1="50" y1="240" x2="800" y2="240" stroke="black"/>{"".join(bars)}<text x="30" y="305" font-family="sans-serif" font-size="12">Exact charged work; [pcc:unverified]; accounting correction, not a new collector</text></svg>')
 lines=['Independent-replay accounting correction','[pcc:unverified]',f"Producer reproduction: {result['reproduction']['status']}"]
 for arm,fitted in result['fits'].items():
  if fitted:lines.append(f"{arm} total-work exponent {fitted['exponent']:.6f}, n={fitted['samples']}")
 for name in ['p4_vs_d0','p8_vs_d0']:lines.append(f"{name} median {result[name]['median_ratio']}")
 for arm in arms:lines.append(f"{arm} replay share {result['accounting_by_arm'][arm]['independent_replay_share']:.6f}")
 lines.append('Accounting correction only; no asymptotic or sub-rho claim.');stream=['BT','/F1 10 Tf','45 800 Td','14 TL']
 for line in lines:stream.append(f"({line.replace('(',chr(92)+'(').replace(')',chr(92)+')')}) Tj T*")
 stream.append('ET');stream='\n'.join(stream).encode();objects=[b'<< /Type /Catalog /Pages 2 0 R >>',b'<< /Type /Pages /Kids [3 0 R] /Count 1 >>',b'<< /Type /Page /Parent 2 0 R /MediaBox [0 0 612 842] /Resources << /Font << /F1 5 0 R >> >> /Contents 4 0 R >>',b'<< /Length '+str(len(stream)).encode()+b' >>\nstream\n'+stream+b'\nendstream',b'<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica >>'];pdf=bytearray(b'%PDF-1.4\n');offsets=[0]
 for i,obj in enumerate(objects,1):offsets.append(len(pdf));pdf.extend(f'{i} 0 obj\n'.encode()+obj+b'\nendobj\n')
 xref=len(pdf);pdf.extend(b'xref\n0 6\n0000000000 65535 f \n')
 for offset in offsets[1:]:pdf.extend(f'{offset:010d} 00000 n \n'.encode())
 pdf.extend(f'trailer << /Size 6 /Root 1 0 R >>\nstartxref\n{xref}\n%%EOF\n'.encode());out.with_suffix('.pdf').write_bytes(pdf)
def main():
 p=argparse.ArgumentParser();p.add_argument('run',type=Path);p.add_argument('--out',type=Path,required=True);p.add_argument('--reference-d0',type=Path,required=True);p.add_argument('--previous-primed',type=Path,required=True);a=p.parse_args();rows=[]
 with (a.run/'rows.jsonl').open() as h:
  for line in h:
   raw=json.loads(line);run=raw['runs'][0];row=run.get('report') or {**raw['cell'],'complete':False};row['timed_out']=run['timed_out'];row['clean_process']=process_clean(raw);row['repeatable']=raw.get('mathematical_json_equal');row['replay_repeatable']=raw.get('replay_json_equal');row['admitted']=admitted(row);rows.append(row)
 for row in rows:
  if not row.get('work'):continue
  assert row['work']==added(row['producer_work'],row['independent_replay_work']);assert row['replay']['independent_work']==row['independent_replay_work'];assert charged(row['work'])==row['complete_work'];assert charged(row['work'],0)==row['work_sensitivity_0'] and charged(row['work'],32)==row['work_sensitivity_32'];assert charged(row['null_work'])==row['null_analysis_work']
  assert row['natural_partials']==row['replay']['partials'];assert row['replay']['extra_terms']==row['total_extra_terms'];assert row['total_steps']==row['natural_steps']+row['base_steps'];assert row['max_extra_terms']<=row['base_budget'];assert row['base_steps']==row['base_budget']
 previous_digest=hashlib.sha256(a.previous_primed.read_bytes()).hexdigest()
 if previous_digest!=PREVIOUS_PRIMED_SHA256:raise SystemExit('previous primed digest mismatch')
 previous=json.loads(a.previous_primed.read_text());old={(r['bits'],r['seed'],r['arm']):r for r in previous['rows']};new={(r['bits'],r['seed'],r['arm']):r for r in rows if r.get('work')};mismatches=[]
 fields=['rank','independent','duplicates','trivial','accepted_edges','unique_edges','recovered','correct','graph','signed_graph','nulls','null_work','natural_partials','total_extra_terms','total_steps','natural_steps','base_steps','max_extra_terms']
 for key in sorted(old):
  if key not in new:mismatches.append({'cell':key,'missing':True});continue
  changed=[f for f in fields if old[key].get(f)!=new[key].get(f)]
  if old[key]['work']!=new[key]['producer_work']:changed.append('work_vs_producer_work')
  if old[key]['complete_work']!=charged(new[key]['producer_work']):changed.append('complete_vs_producer_complete')
  if changed:mismatches.append({'cell':key,'fields':changed})
 d0_digest=hashlib.sha256(a.reference_d0.read_bytes()).hexdigest()
 if d0_digest!=REFERENCE_D0_SHA256:raise SystemExit('reference digest mismatch')
 reference=json.loads(a.reference_d0.read_text());reference_old={(r['bits'],r['seed']):r for r in reference['rows'] if r['arm']=='dense2lp'};reference_fields=['complete_work','rank','independent','duplicates','trivial','accepted_edges','unique_edges','recovered','correct','graph','signed_graph','nulls','null_work']
 for key,old_row in sorted(reference_old.items()):
  new_row=new.get((key[0],key[1],'d0'))
  if new_row is None:mismatches.append({'pinned_cell':key,'missing':True});continue
  changed=[f for f in reference_fields if f!='complete_work' and old_row.get(f)!=new_row.get(f)]
  if old_row['work']!=new_row['producer_work']:changed.append('pinned_work_vs_producer')
  if old_row['complete_work']!=charged(new_row['producer_work']):changed.append('pinned_complete_vs_producer')
  if changed:mismatches.append({'pinned_cell':key,'fields':changed})
 reproduction={'status':'PASS' if not mismatches and len(new)==72 else 'FAIL','cells':len(new),'previous_cells':len(old),'pinned_cells':len(reference_old),'mismatches':mismatches,'reference_sha256':d0_digest,'previous_primed_sha256':previous_digest}
 if reproduction['status']!='PASS':raise SystemExit('producer reproduction failed; fits and paired ratios suppressed')
 points=defaultdict(list)
 for row in rows:
  if row['admitted']:points[row['arm']].append((row['b'],row['complete_work']))
 fits={arm:fit(v) for arm,v in points.items()};by={arm:{(r['bits'],r['seed']):r for r in rows if r['arm']==arm and r['admitted']} for arm in ['d0','p4','p8']}
 def compare(arm):
  keys=sorted(set(by[arm])&set(by['d0']));return paired([(by[arm][k]['complete_work'],by['d0'][k]['complete_work']) for k in keys])
 def yield_summary(arm):
  selected=[r for r in rows if r['arm']==arm and r['admitted']];partials=sum(r['natural_partials'] for r in selected);independent=sum(r['independent'] for r in selected)
  return {'cells':len(selected),'natural_partials':partials,'independent':independent,'natural_partials_per_independent':partials/independent,'complete_work_per_independent':sum(r['complete_work'] for r in selected)/independent,'mean_extra_terms_per_partial':sum(r['total_extra_terms'] for r in selected)/partials,'max_extra_terms':max(r['max_extra_terms'] for r in selected),'base_steps':sum(r['base_steps'] for r in selected)}
 def accounting(arm):
  selected=[r for r in rows if r['arm']==arm and r['admitted']];historical=sum(old[r['bits'],r['seed'],r['arm']]['complete_work'] for r in selected);producer=sum(charged(r['producer_work']) for r in selected);replay=sum(charged(r['independent_replay_work']) for r in selected);corrected=sum(r['complete_work'] for r in selected)
  assert historical==producer and producer+replay==corrected
  return {'historical_producer_only_work':historical,'producer_work':producer,'independent_replay_work':replay,'corrected_work':corrected,'corrected_over_historical':corrected/historical,'independent_replay_share':replay/corrected}
 def aggregate(arm):
  keys=sorted(set(by[arm])&set(by['d0']));candidate=sum(by[arm][k]['complete_work'] for k in keys);baseline=sum(by['d0'][k]['complete_work'] for k in keys)
  return {'pairs':len(keys),'candidate_work':candidate,'d0_work':baseline,'ratio':candidate/baseline}
 censored=[{'bits':r['bits'],'seed':r['seed'],'arm':r['arm'],'complete_work':r.get('complete_work')} for r in rows if not r['admitted']]
 result={'schema':'replay-accounting-fit/v1','claim_status':'[pcc:unverified]','admission':'rank B+1, correct target, complete replay, exact nonzero replay work, cap compliance, two clean repeats','reproduction':reproduction,'fits':fits,'p4_vs_d0':compare('p4'),'p8_vs_d0':compare('p8'),'paired_aggregate':{'p4_vs_d0':aggregate('p4'),'p8_vs_d0':aggregate('p8')},'censored_cells':censored,'yield_by_arm':{arm:yield_summary(arm) for arm in ['d0','p4','p8']},'accounting_by_arm':{arm:accounting(arm) for arm in ['d0','p4','p8']},'rows':rows};a.out.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
 lines=['# Independent-replay accounting results','','All outcomes are `[pcc:unverified]`. Only admitted cells enter fits or ratios.',f"Producer reproduction: {reproduction['status']}.",'', '| bits | seed | arm | B | rank | producer work | replay work | total work | replay share | admitted |','|---:|---:|---|---:|---:|---:|---:|---:|---:|---|']
 for r in sorted(rows,key=lambda x:(x['bits'],x['seed'],x['arm'])):lines.append(f"| {r['bits']} | {r['seed']} | {r['arm']} | {r.get('b')} | {r.get('rank')} | {charged(r['producer_work'])} | {charged(r['independent_replay_work'])} | {r.get('complete_work')} | {charged(r['independent_replay_work'])/r['complete_work']:.9f} | {r['admitted']} |")
 a.out.with_suffix('.md').write_text('\n'.join(lines)+'\n');visuals(result,a.out);print(json.dumps({'reproduction':reproduction,'fits':fits,'p4_vs_d0':result['p4_vs_d0'],'p8_vs_d0':result['p8_vs_d0'],'accounting_by_arm':result['accounting_by_arm']},indent=2))
if __name__=='__main__':main()
