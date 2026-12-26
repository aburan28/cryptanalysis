#!/usr/bin/env python3
"""Admission-controlled analysis for Batched dense pair-table inversion."""
import argparse,hashlib,json,math
from collections import defaultdict
from pathlib import Path
CAP=100_000_000
BASELINE_SHA256='94ed01d414b04c9a00f2bf3b65dcaa18db9c27c4b64c798a7ede8acb337bcdad'
ARMS=['d0br','p8br','d0bt','p8bt']
PAIRS=[('d0bt','d0br'),('p8bt','p8br')]
def process_clean(raw):
 return len(raw.get('runs',[]))==2 and all(r.get('exit_code')==0 and r.get('timed_out') is False and r.get('report') is not None for r in raw['runs'])
def admitted(row):
 p=row.get('replay') or {};w=row.get('complete_work');iw=row.get('independent_replay_work') or {};batches=row.get('candidate_batches')
 return row.get('complete') is True and row.get('clean_process') is True and row.get('repeatable') is True and row.get('replay_repeatable') is True and row.get('timed_out') is False and type(w) is int and 0<w<=CAP and row.get('rank')==row.get('b',0)+1 and row.get('correct') is True and row.get('failed_replay')==0 and row.get('failed_partial_replay')==0 and type(iw.get('fp_inv')) is int and iw.get('fp_inv')==0 and charged(iw)>0 and p.get('mode')=='wide_windowed_closed_relations' and p.get('window_table_additions')==508 and p.get('failed')==0 and p.get('partials_failed')==0 and p.get('target_replayed') is True and p.get('replayed')==p.get('relations') and p.get('partials_replayed')==0 and p.get('partial_candidates_not_replayed')==p.get('partials') and p.get('extra_terms')==row.get('total_extra_terms') and p.get('extra_terms_replayed')==0 and type(batches) is int and 0<=batches<=row.get('total_steps',-1) and row.get('arm') in ARMS and batches>0
def fit(points):
 points=[(b,w) for b,w in points if b>1 and w>0]
 if len({b for b,_ in points})<2:return None
 xs=[math.log(b) for b,_ in points];ys=[math.log(w) for _,w in points];mx=sum(xs)/len(xs);my=sum(ys)/len(ys);den=sum((x-mx)**2 for x in xs);slope=sum((x-mx)*(y-my) for x,y in zip(xs,ys))/den;intercept=my-slope*mx;rss=sum((y-intercept-slope*x)**2 for x,y in zip(xs,ys));return {'exponent':slope,'intercept':intercept,'rss':rss,'samples':len(points),'distinct_b':len({b for b,_ in points}),'descriptive_only':True}
def median(v):
 v=sorted(v);n=len(v)
 if not n:return None
 return v[n//2] if n%2 else (v[n//2-1]+v[n//2])/2
def paired(pairs):
 pairs=[(c,r) for c,r in pairs if c>0 and r>0];ratios=[c/r for c,r in pairs];saved=[r-c for c,r in pairs];wins=sum(c<r for c,r in pairs);losses=sum(c>r for c,r in pairs);ties=sum(c==r for c,r in pairs);n=wins+losses;k=min(wins,losses);p=min(1.0,2*sum(math.comb(n,i) for i in range(k+1))/2**n) if n else None
 return {'pairs':len(pairs),'candidate_lower':wins,'candidate_higher':losses,'ties':ties,'median_ratio':median(ratios),'min_ratio':min(ratios) if ratios else None,'max_ratio':max(ratios) if ratios else None,'median_saved_work':median(saved),'min_saved_work':min(saved) if saved else None,'max_saved_work':max(saved) if saved else None,'two_sided_sign_p':p}
def charged(w,inv=16):return sum(w.values())+(inv-1)*w['fp_inv']
def added(a,b):return {k:a[k]+b[k] for k in a}
def replay_reproduction_changes(old,new):return [f'replay.{k}' for k,v in old.items() if new.get(k)!=v]
def visuals(result,out):
 comparisons=result['paired_comparisons'];bars=[]
 for i,name in enumerate(('d0bt_vs_d0br','p8bt_vs_p8br')):
  ratio=comparisons[name]['median_ratio']
  if ratio is None:continue
  x=150+i*330;baseline=180;candidate=180*ratio;bars.extend([f'<rect x="{x}" y="{250-baseline}" width="70" height="{baseline}" fill="#3568a8"/>',f'<rect x="{x+90}" y="{250-candidate}" width="70" height="{candidate}" fill="#d97706"/>',f'<text x="{x+80}" y="278" text-anchor="middle">{name}</text>',f'<text x="{x+125}" y="{240-candidate}" text-anchor="middle">{ratio:.6f}</text>'])
 out.with_suffix('.svg').write_text(f'<svg xmlns="http://www.w3.org/2000/svg" width="850" height="340"><rect width="100%" height="100%" fill="white"/><text x="30" y="35" font-family="sans-serif" font-size="20">Median matched total-work ratio: baseline (blue), batched (orange)</text><line x1="70" y1="250" x2="790" y2="250" stroke="black"/>{"".join(bars)}<text x="30" y="315" font-family="sans-serif" font-size="12">Exact charged work; [pcc:unverified]; toy engineering only, no asymptotic or sub-rho claim</text></svg>')
 lines=['Batched dense pair-table inversion','[pcc:unverified]',f"Baseline reproduction: {result['reproduction']['status']}",f"Document and replay parity: {result['parity']['status']}"]
 for name,value in comparisons.items():lines.append(f"{name}: matched pairs={value['pairs']}, median ratio={value['median_ratio']}, aggregate ratio={result['paired_aggregate'][name]['ratio']}")
 lines.append('Known constant-factor engineering; no asymptotic or sub-rho claim.');stream=['BT','/F1 10 Tf','45 800 Td','14 TL']
 for line in lines:stream.append(f"({str(line).replace('(',chr(92)+'(').replace(')',chr(92)+')')}) Tj T*")
 stream.append('ET');stream='\n'.join(stream).encode();objects=[b'<< /Type /Catalog /Pages 2 0 R >>',b'<< /Type /Pages /Kids [3 0 R] /Count 1 >>',b'<< /Type /Page /Parent 2 0 R /MediaBox [0 0 612 842] /Resources << /Font << /F1 5 0 R >> >> /Contents 4 0 R >>',b'<< /Length '+str(len(stream)).encode()+b' >>\nstream\n'+stream+b'\nendstream',b'<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica >>'];pdf=bytearray(b'%PDF-1.4\n');offsets=[0]
 for i,obj in enumerate(objects,1):offsets.append(len(pdf));pdf.extend(f'{i} 0 obj\n'.encode()+obj+b'\nendobj\n')
 xref=len(pdf);pdf.extend(b'xref\n0 6\n0000000000 65535 f \n')
 for offset in offsets[1:]:pdf.extend(f'{offset:010d} 00000 n \n'.encode())
 pdf.extend(f'trailer << /Size 6 /Root 1 0 R >>\nstartxref\n{xref}\n%%EOF\n'.encode());out.with_suffix('.pdf').write_bytes(pdf)
def main():
 p=argparse.ArgumentParser();p.add_argument('run',type=Path);p.add_argument('--out',type=Path,required=True);p.add_argument('--baseline',type=Path,required=True);p.add_argument('--smoke',action='store_true');a=p.parse_args();rows=[]
 with (a.run/'rows.jsonl').open() as h:
  for line in h:
   raw=json.loads(line);run=raw['runs'][0];row=run.get('report') or {**raw['cell'],'complete':False};row['timed_out']=run['timed_out'];row['clean_process']=process_clean(raw);row['repeatable']=raw.get('mathematical_json_equal');row['replay_repeatable']=raw.get('replay_json_equal');row['admitted']=admitted(row);rows.append(row)
 for row in rows:
  if not row.get('work'):continue
  assert row['work']==added(row['producer_work'],row['independent_replay_work']);assert row['replay']['independent_work']==row['independent_replay_work'];assert charged(row['work'])==row['complete_work'];assert charged(row['work'],0)==row['work_sensitivity_0'] and charged(row['work'],32)==row['work_sensitivity_32'];assert charged(row['null_work'])==row['null_analysis_work']
  assert row['natural_partials']==row['replay']['partials'];assert row['replay']['extra_terms']==row['total_extra_terms'];assert row['total_steps']==row['natural_steps']+row['base_steps'];assert row['max_extra_terms']<=row['base_budget'];assert row['base_steps']==row['base_budget'];assert 0<=row['candidate_batches']<=row['total_steps']
 digest=hashlib.sha256(a.baseline.read_bytes()).hexdigest()
 if digest!=BASELINE_SHA256:raise SystemExit('baseline digest mismatch')
 baseline=json.loads(a.baseline.read_text());old={(r['bits'],r['seed'],r['arm']):r for r in baseline['rows'] if r['arm'] in ('d0br','p8br')};new_all={(r['bits'],r['seed'],r['arm']):r for r in rows if r.get('work')};new={key:row for key,row in new_all.items() if key[2] in ('d0br','p8br')};mismatches=[]
 fields=['p','r','b','pool_size','pair_table_entries','accepted_edges','unique_edges','rank','independent','duplicates','trivial','failed_replay','failed_partial_replay','recovered','correct','complete','complete_work','work_sensitivity_0','work_sensitivity_32','null_analysis_work','work','producer_work','independent_replay_work','null_work','graph','signed_graph','nulls','base_period','base_budget','total_steps','natural_steps','base_steps','natural_partials','total_extra_terms','max_extra_terms']
 expected_keys={(r['bits'],r['seed'],r['arm']) for r in rows if r.get('arm') in ('d0br','p8br')};expected_cells=4 if a.smoke else 96;baseline_censored=0
 for key in sorted(expected_keys):
  if key not in old:mismatches.append({'cell':key,'missing_baseline':True});continue
  if key not in new:baseline_censored+=1;continue
  changed=[f for f in fields if old[key].get(f)!=new[key].get(f)]
  changed.extend(replay_reproduction_changes(old[key]['replay'],new[key]['replay']))
  if changed:mismatches.append({'cell':key,'fields':changed})
 reproduction={'status':'PASS' if not mismatches and (len(old)==48 or (a.smoke and len(old)==2)) and len(new)+baseline_censored==expected_cells//2 and len(expected_keys)==expected_cells//2 else 'FAIL','cells':len(new_all),'baseline_cells':len(expected_keys),'mismatches':mismatches,'baseline_sha256':digest}
 parity_mismatches=[];parity_pairs=0;ignored={'schema','arm','complete','complete_work','work_sensitivity_0','work_sensitivity_32','work','producer_work','candidate_batches','clean_process','repeatable','replay_repeatable','admitted','timed_out'}
 for candidate,reference in PAIRS:
  for (bits,seed),base in sorted({(r['bits'],r['seed']):r for r in rows if r['arm']==reference and r['admitted']}.items()):
   cand=new_all.get((bits,seed,candidate))
   if cand is None or not cand['admitted']:continue
   parity_pairs+=1;changed=[f for f in base if f not in ignored and base.get(f)!=cand.get(f)]
   left=a.run/f'b{bits}-s{seed}-{reference}.replay.json';right=a.run/f'b{bits}-s{seed}-{candidate}.replay.json'
   if not left.exists() or not right.exists() or left.read_bytes()!=right.read_bytes():changed.append('replay_document_bytes')
   if changed:parity_mismatches.append({'cell':[bits,seed,candidate],'fields':changed})
 parity={'status':'PASS' if not parity_mismatches and parity_pairs>0 else 'FAIL','scope':'every mutually admitted pair; admission differences are cap/censor transitions','pairs':parity_pairs,'mismatches':parity_mismatches}
 if reproduction['status']!='PASS' or parity['status']!='PASS':raise SystemExit('reproduction or parity failed; comparisons suppressed\n'+json.dumps({'reproduction':reproduction,'parity':parity},indent=2))
 points=defaultdict(list)
 for row in rows:
  if row['admitted']:points[row['arm']].append((row['b'],row['complete_work']))
 fits={arm:fit(v) for arm,v in points.items()};by={arm:{(r['bits'],r['seed']):r for r in rows if r['arm']==arm and r['admitted']} for arm in ARMS}
 def compare(candidate,reference):
  keys=sorted(set(by[candidate])&set(by[reference]));return paired([(by[candidate][k]['complete_work'],by[reference][k]['complete_work']) for k in keys])
 def aggregate(candidate,reference):
  keys=sorted(set(by[candidate])&set(by[reference]));cw=sum(by[candidate][k]['complete_work'] for k in keys);rw=sum(by[reference][k]['complete_work'] for k in keys);cp=sum(charged(by[candidate][k]['producer_work']) for k in keys);rp=sum(charged(by[reference][k]['producer_work']) for k in keys);cs=sum(by[candidate][k]['producer_work']['scalar_ops'] for k in keys);rs=sum(by[reference][k]['producer_work']['scalar_ops'] for k in keys)
  return {'pairs':len(keys),'candidate_work':cw,'baseline_work':rw,'saved_work':rw-cw,'ratio':cw/rw if rw else None,'candidate_producer_work':cp,'baseline_producer_work':rp,'producer_ratio':cp/rp if rp else None,'candidate_scalar_ops':cs,'baseline_scalar_ops':rs,'scalar_ratio':cs/rs if rs else None}
 def accounting(arm):
  selected=[r for r in rows if r['arm']==arm and r['admitted']];producer=sum(charged(r['producer_work']) for r in selected);replay=sum(charged(r['independent_replay_work']) for r in selected)
  return {'cells':len(selected),'producer_work':producer,'independent_replay_work':replay,'total_work':producer+replay,'producer_inverses':sum(r['producer_work']['fp_inv'] for r in selected),'replay_inverses':sum(r['independent_replay_work']['fp_inv'] for r in selected),'producer_scalar_ops':sum(r['producer_work']['scalar_ops'] for r in selected),'replay_scalar_ops':sum(r['independent_replay_work']['scalar_ops'] for r in selected),'candidate_batches':sum(r['candidate_batches'] for r in selected)}
 censored=[{'bits':r['bits'],'seed':r['seed'],'arm':r['arm'],'complete_work':r.get('complete_work'),'timed_out':r.get('timed_out')} for r in rows if not r['admitted']];transitions=[]
 for candidate,reference in PAIRS:
  for key in sorted({(r['bits'],r['seed']) for r in rows if r['arm'] in (candidate,reference)}):
   c=by[candidate].get(key);r=by[reference].get(key)
   if bool(c)!=bool(r):transitions.append({'bits':key[0],'seed':key[1],'candidate':candidate,'reference':reference,'candidate_admitted':bool(c),'reference_admitted':bool(r)})
 a.out.parent.mkdir(parents=True,exist_ok=True);result={'schema':'batched-pair-table-fit/v1','claim_status':'[pcc:unverified]','interpretation':'toy constant-factor engineering only; finite fits are descriptive and establish no asymptotic or sub-rho result','admission':'rank B+1, correct coordinate-only target, width-8 closed replay, exact nonzero replay work, cap compliance, two clean repeats','reproduction':reproduction,'parity':parity,'fits':fits,'paired_comparisons':{f'{c}_vs_{r}':compare(c,r) for c,r in PAIRS},'paired_aggregate':{f'{c}_vs_{r}':aggregate(c,r) for c,r in PAIRS},'accounting_by_arm':{arm:accounting(arm) for arm in ARMS},'censored_cells':censored,'cap_transitions':transitions,'rows':rows};a.out.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
 lines=['# Batched dense pair-table inversion results','','All outcomes are `[pcc:unverified]`. Only admitted cells enter fits or ratios. This is toy engineering, with no asymptotic or sub-rho claim.',f"Baseline reproduction: {reproduction['status']}; document/replay parity: {parity['status']}.",'', '| bits | seed | arm | B | rank | producer work | replay work | total work | producer inverses | batches | admitted |','|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---|']
 for r in sorted(rows,key=lambda x:(x['bits'],x['seed'],x['arm'])):
  if not r.get('work'):lines.append(f"| {r['bits']} | {r['seed']} | {r['arm']} | {r.get('b')} | {r.get('rank')} | — | — | {r.get('complete_work')} | — | — | False |");continue
  lines.append(f"| {r['bits']} | {r['seed']} | {r['arm']} | {r['b']} | {r['rank']} | {charged(r['producer_work'])} | {charged(r['independent_replay_work'])} | {r['complete_work']} | {r['producer_work']['fp_inv']} | {r['candidate_batches']} | {r['admitted']} |")
 a.out.with_suffix('.md').write_text('\n'.join(lines)+'\n');visuals(result,a.out);print(json.dumps({'reproduction':reproduction,'parity':parity,'paired_comparisons':result['paired_comparisons'],'paired_aggregate':result['paired_aggregate'],'accounting_by_arm':result['accounting_by_arm'],'cap_transitions':transitions},indent=2))
if __name__=='__main__':main()
