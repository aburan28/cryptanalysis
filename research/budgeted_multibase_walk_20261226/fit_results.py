#!/usr/bin/env python3
"""Admission-controlled analysis for tracked multi-base walks."""
import argparse,hashlib,json,math
from collections import defaultdict
from pathlib import Path
CAP=100_000_000
REFERENCE_D0_SHA256='863ad16266bfb518e5b89de665e1ab2fa21e48b0ac4468e250d689c4ca688914'
REFERENCE_M2_SHA256='254472d4757dc1eb9bd8f4826964039d12b74627ba8587e0f8ed65c42114f48f'
def process_clean(raw):
 return len(raw.get('runs',[]))==2 and all(r.get('exit_code')==0 and r.get('timed_out') is False and r.get('report') is not None for r in raw['runs'])
def admitted(row):
 p=row.get('replay') or {};w=row.get('complete_work')
 return row.get('complete') is True and row.get('clean_process') is True and row.get('repeatable') is True and row.get('replay_repeatable') is True and row.get('timed_out') is False and type(w) is int and 0<w<=CAP and row.get('rank')==row.get('b',0)+1 and row.get('correct') is True and row.get('failed_replay')==0 and row.get('failed_partial_replay')==0 and p.get('failed')==0 and p.get('partials_failed')==0 and p.get('target_replayed') is True and p.get('replayed')==p.get('relations') and p.get('partials_replayed')==p.get('partials') and p.get('extra_terms')==row.get('total_extra_terms') and p.get('extra_terms_replayed')==row.get('total_extra_terms')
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
def visuals(result,out):
 arms=['d0','b4','b8'];counts={a:sum(r['admitted'] for r in result['rows'] if r['arm']==a) for a in arms};maximum=max(counts.values()) or 1;bars=[]
 for i,a in enumerate(arms):
  h=180*counts[a]/maximum;x=90+i*240;bars.extend([f'<rect x="{x}" y="{240-h}" width="100" height="{h}" fill="#3568a8"/>',f'<text x="{x+50}" y="265" text-anchor="middle">{a}</text>',f'<text x="{x+50}" y="{230-h}" text-anchor="middle">{counts[a]}</text>'])
 out.with_suffix('.svg').write_text(f'<svg xmlns="http://www.w3.org/2000/svg" width="850" height="340"><rect width="100%" height="100%" fill="white"/><text x="30" y="35" font-family="sans-serif" font-size="20">Budgeted multi-base walks: admitted complete cells</text><line x1="50" y1="240" x2="800" y2="240" stroke="black"/>{"".join(bars)}<text x="30" y="305" font-family="sans-serif" font-size="12">Frozen Rust rows; [pcc:unverified]</text></svg>')
 lines=['Prefix-budgeted multi-base walks','[pcc:unverified]',f"Admitted D0/B4/B8: {counts['d0']}/{counts['b4']}/{counts['b8']}",f"D0 reproduction: {result['d0_reproduction']['status']}"]
 for arm,fitted in result['fits'].items():
  if fitted:lines.append(f"{arm} exponent {fitted['exponent']:.6f}, n={fitted['samples']}")
 for name in ['b4_vs_d0','b8_vs_d0','b4_vs_m2','b8_vs_m2']:lines.append(f"{name} median {result[name]['median_ratio']}")
 lines.append('Row width is not rank evidence; no sub-rho claim.');stream=['BT','/F1 10 Tf','45 800 Td','14 TL']
 for line in lines:stream.append(f"({line.replace('(',chr(92)+'(').replace(')',chr(92)+')')}) Tj T*")
 stream.append('ET');stream='\n'.join(stream).encode();objects=[b'<< /Type /Catalog /Pages 2 0 R >>',b'<< /Type /Pages /Kids [3 0 R] /Count 1 >>',b'<< /Type /Page /Parent 2 0 R /MediaBox [0 0 612 842] /Resources << /Font << /F1 5 0 R >> >> /Contents 4 0 R >>',b'<< /Length '+str(len(stream)).encode()+b' >>\nstream\n'+stream+b'\nendstream',b'<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica >>'];pdf=bytearray(b'%PDF-1.4\n');offsets=[0]
 for i,obj in enumerate(objects,1):offsets.append(len(pdf));pdf.extend(f'{i} 0 obj\n'.encode()+obj+b'\nendobj\n')
 xref=len(pdf);pdf.extend(b'xref\n0 6\n0000000000 65535 f \n')
 for offset in offsets[1:]:pdf.extend(f'{offset:010d} 00000 n \n'.encode())
 pdf.extend(f'trailer << /Size 6 /Root 1 0 R >>\nstartxref\n{xref}\n%%EOF\n'.encode());out.with_suffix('.pdf').write_bytes(pdf)
def main():
 p=argparse.ArgumentParser();p.add_argument('run',type=Path);p.add_argument('--out',type=Path,required=True);p.add_argument('--reference-d0',type=Path,required=True);p.add_argument('--reference-m2',type=Path,required=True);a=p.parse_args();rows=[]
 with (a.run/'rows.jsonl').open() as h:
  for line in h:
   raw=json.loads(line);run=raw['runs'][0];row=run.get('report') or {**raw['cell'],'complete':False};row['timed_out']=run['timed_out'];row['clean_process']=process_clean(raw);row['repeatable']=raw.get('mathematical_json_equal');row['replay_repeatable']=raw.get('replay_json_equal');row['admitted']=admitted(row);rows.append(row)
 for row in rows:
  if not row.get('work'):continue
  assert charged(row['work'])==row['complete_work'];assert charged(row['work'],0)==row['work_sensitivity_0'] and charged(row['work'],32)==row['work_sensitivity_32'];assert charged(row['null_work'])==row['null_analysis_work']
  assert row['natural_partials']==row['replay']['partials'];assert row['replay']['extra_terms']==row['total_extra_terms'];period=row['base_period'];budget=row['base_budget'];assert row['total_steps']==row['natural_steps']+row['base_steps'];assert row['max_extra_terms']<=budget
  assert row['base_steps']==(min(row['total_steps']//period,budget) if period else 0)
  if period==0:assert row['total_extra_terms']==0
 points=defaultdict(list)
 for row in rows:
  if row['admitted']:points[row['arm']].append((row['b'],row['complete_work']))
 fits={arm:fit(v) for arm,v in points.items()};by={arm:{(r['bits'],r['seed']):r for r in rows if r['arm']==arm and r['admitted']} for arm in ['d0','b4','b8']}
 d0_digest=hashlib.sha256(a.reference_d0.read_bytes()).hexdigest();m2_digest=hashlib.sha256(a.reference_m2.read_bytes()).hexdigest()
 if d0_digest!=REFERENCE_D0_SHA256 or m2_digest!=REFERENCE_M2_SHA256:raise SystemExit('reference digest mismatch')
 d0_ref=json.loads(a.reference_d0.read_text());m2_ref=json.loads(a.reference_m2.read_text());old={(r['bits'],r['seed']):r for r in d0_ref['rows'] if r['arm']=='dense2lp'};new=by['d0'];mismatches=[];fields=['complete_work','work','rank','independent','duplicates','trivial','accepted_edges','unique_edges','recovered','correct','complete','graph','signed_graph','nulls','null_work']
 for key in sorted(set(old)|set(new)):
  if key not in old or key not in new:mismatches.append({'cell':key,'missing':True});continue
  changed=[f for f in fields if old[key].get(f)!=new[key].get(f)]
  if changed:mismatches.append({'cell':key,'fields':changed})
 reproduction={'status':'PASS' if not mismatches and len(new)==12 else 'FAIL','cells':len(new),'mismatches':mismatches,'reference_sha256':d0_digest}
 if reproduction['status']!='PASS':raise SystemExit('D0 reproduction failed; fits and paired ratios suppressed')
 old_m2={(r['bits'],r['seed']):r for r in m2_ref['rows'] if r['arm']=='m2' and r['admitted']}
 if len(old_m2)!=12:raise SystemExit('pinned M2 reference must contain 12 admitted cells')
 def compare(arm,reference):
  refs=by['d0'] if reference=='d0' else old_m2;keys=sorted(set(by[arm])&set(refs));return paired([(by[arm][k]['complete_work'],refs[k]['complete_work']) for k in keys])
 def yield_summary(arm):
  selected=[r for r in rows if r['arm']==arm and r['admitted']];partials=sum(r['natural_partials'] for r in selected);independent=sum(r['independent'] for r in selected);work=sum(r['complete_work'] for r in selected)
  return {'cells':len(selected),'natural_partials':partials,'independent':independent,'natural_partials_per_independent':partials/independent if independent else None,'complete_work_per_independent':work/independent if independent else None,'mean_extra_terms_per_partial':sum(r['total_extra_terms'] for r in selected)/partials if partials else None,'max_extra_terms':max((r['max_extra_terms'] for r in selected),default=0),'base_steps':sum(r['base_steps'] for r in selected)}
 yield_by_arm={arm:yield_summary(arm) for arm in ['d0','b4','b8']}
 result={'schema':'budgeted-multibase-walk-fit/v1','claim_status':'[pcc:unverified]','admission':'rank B+1, correct target, complete multi-base replay, cap compliance, two clean repeats','fits':fits,'b4_vs_d0':compare('b4','d0'),'b8_vs_d0':compare('b8','d0'),'b4_vs_m2':compare('b4','m2'),'b8_vs_m2':compare('b8','m2'),'yield_by_arm':yield_by_arm,'d0_reproduction':reproduction,'m2_reference':{'status':'PASS','cells':12,'reference_sha256':m2_digest},'rows':rows};a.out.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
 lines=['# Prefix-budgeted multi-base walk results','','All outcomes are `[pcc:unverified]`. Only admitted cells enter fits or ratios.','',f"D0 reproduction: {reproduction['status']}; previous M2 reference: PASS.",'', '| bits | seed | arm | B | rank | budget | total steps | natural steps | base steps | partials | extra total | extra max | independent | duplicates | work | admitted |','|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|']
 for r in sorted(rows,key=lambda x:(x['bits'],x['seed'],x['arm'])):lines.append(f"| {r['bits']} | {r['seed']} | {r['arm']} | {r.get('b')} | {r.get('rank')} | {r.get('base_budget')} | {r.get('total_steps')} | {r.get('natural_steps')} | {r.get('base_steps')} | {r.get('natural_partials')} | {r.get('total_extra_terms')} | {r.get('max_extra_terms')} | {r.get('independent')} | {r.get('duplicates')} | {r.get('complete_work')} | {r['admitted']} |")
 a.out.with_suffix('.md').write_text('\n'.join(lines)+'\n');visuals(result,a.out);print(json.dumps({'fits':fits,'b4_vs_d0':result['b4_vs_d0'],'b8_vs_d0':result['b8_vs_d0'],'b4_vs_m2':result['b4_vs_m2'],'b8_vs_m2':result['b8_vs_m2'],'yield_by_arm':yield_by_arm,'d0_reproduction':reproduction},indent=2))
if __name__=='__main__':main()
