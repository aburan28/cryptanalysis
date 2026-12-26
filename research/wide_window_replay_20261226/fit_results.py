#!/usr/bin/env python3
"""Admission-controlled analysis for width-8 closed-relation replay."""
import argparse,hashlib,json,math
from collections import defaultdict
from pathlib import Path
CAP=100_000_000
PREVIOUS_SHA256='36e7894f7e6852556c100ac328e73d00f3042961f212633d90fcad550adfcd7f'
def process_clean(raw):
 return len(raw.get('runs',[]))==2 and all(r.get('exit_code')==0 and r.get('timed_out') is False and r.get('report') is not None for r in raw['runs'])
def admitted(row):
 p=row.get('replay') or {};w=row.get('complete_work');iw=row.get('independent_replay_work') or {};wide=row.get('arm','').endswith('x');windowed=row.get('arm','').endswith('w')
 common=row.get('complete') is True and row.get('clean_process') is True and row.get('repeatable') is True and row.get('replay_repeatable') is True and row.get('timed_out') is False and type(w) is int and 0<w<=CAP and row.get('rank')==row.get('b',0)+1 and row.get('correct') is True and row.get('failed_replay')==0 and row.get('failed_partial_replay')==0 and type(iw.get('fp_inv')) is int and charged(iw)>0 and p.get('failed')==0 and p.get('partials_failed')==0 and p.get('target_replayed') is True and p.get('replayed')==p.get('relations') and p.get('extra_terms')==row.get('total_extra_terms')
 if not common:return False
 expected_mode='wide_windowed_closed_relations' if wide else ('windowed_closed_relations' if windowed else 'jacobian_closed_relations')
 if iw['fp_inv']!=0 or p.get('window_table_additions')!=(510 if wide else (28 if windowed else 0)):return False
 return p.get('mode')==expected_mode and p.get('partials_replayed')==0 and p.get('partial_candidates_not_replayed')==p.get('partials') and p.get('extra_terms_replayed')==0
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
 pairs=['d0x_vs_d0w','p8x_vs_p8w'];maximum=max(result['paired_aggregate'][p]['closure_work'] for p in pairs);bars=[]
 for i,name in enumerate(pairs):
  v=result['paired_aggregate'][name];full=180*v['full_work']/maximum;closed=180*v['closure_work']/maximum;x=180+i*360;bars.extend([f'<rect x="{x}" y="{240-full}" width="90" height="{full}" fill="#3568a8"/>',f'<rect x="{x+100}" y="{240-closed}" width="90" height="{closed}" fill="#d97706"/>',f'<text x="{x+95}" y="265" text-anchor="middle">{name}</text>',f'<text x="{x+95}" y="285" text-anchor="middle">ratio {v["ratio"]:.6f}</text>'])
 out.with_suffix('.svg').write_text(f'<svg xmlns="http://www.w3.org/2000/svg" width="850" height="340"><rect width="100%" height="100%" fill="white"/><text x="30" y="35" font-family="sans-serif" font-size="20">Matched work: width-4 (blue) versus width-8 (orange)</text><line x1="50" y1="240" x2="800" y2="240" stroke="black"/>{"".join(bars)}<text x="30" y="320" font-family="sans-serif" font-size="12">Exact charged work; [pcc:unverified]; engineering comparison only</text></svg>')
 lines=['Width-8 closed-relation replay','[pcc:unverified]',f"Reproduction: {result['reproduction']['status']}"]
 for arm,fitted in result['fits'].items():
  if fitted:lines.append(f"{arm} exponent {fitted['exponent']:.6f}, n={fitted['samples']}")
 for name in pairs:lines.append(f"{name} median {result[name]['median_ratio']}, aggregate {result['paired_aggregate'][name]['ratio']}")
 lines.append('All closed relations and targets replayed; no asymptotic or sub-rho claim.');stream=['BT','/F1 10 Tf','45 800 Td','14 TL']
 for line in lines:stream.append(f"({line.replace('(',chr(92)+'(').replace(')',chr(92)+')')}) Tj T*")
 stream.append('ET');stream='\n'.join(stream).encode();objects=[b'<< /Type /Catalog /Pages 2 0 R >>',b'<< /Type /Pages /Kids [3 0 R] /Count 1 >>',b'<< /Type /Page /Parent 2 0 R /MediaBox [0 0 612 842] /Resources << /Font << /F1 5 0 R >> >> /Contents 4 0 R >>',b'<< /Length '+str(len(stream)).encode()+b' >>\nstream\n'+stream+b'\nendstream',b'<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica >>'];pdf=bytearray(b'%PDF-1.4\n');offsets=[0]
 for i,obj in enumerate(objects,1):offsets.append(len(pdf));pdf.extend(f'{i} 0 obj\n'.encode()+obj+b'\nendobj\n')
 xref=len(pdf);pdf.extend(b'xref\n0 6\n0000000000 65535 f \n')
 for offset in offsets[1:]:pdf.extend(f'{offset:010d} 00000 n \n'.encode())
 pdf.extend(f'trailer << /Size 6 /Root 1 0 R >>\nstartxref\n{xref}\n%%EOF\n'.encode());out.with_suffix('.pdf').write_bytes(pdf)
def main():
 p=argparse.ArgumentParser();p.add_argument('run',type=Path);p.add_argument('--out',type=Path,required=True);p.add_argument('--previous',type=Path,required=True);a=p.parse_args();rows=[]
 with (a.run/'rows.jsonl').open() as h:
  for line in h:
   raw=json.loads(line);run=raw['runs'][0];row=run.get('report') or {**raw['cell'],'complete':False};row['timed_out']=run['timed_out'];row['clean_process']=process_clean(raw);row['repeatable']=raw.get('mathematical_json_equal');row['replay_repeatable']=raw.get('replay_json_equal');row['admitted']=admitted(row);rows.append(row)
 for row in rows:
  if not row.get('work'):continue
  assert row['work']==added(row['producer_work'],row['independent_replay_work']);assert row['replay']['independent_work']==row['independent_replay_work'];assert charged(row['work'])==row['complete_work'];assert charged(row['work'],0)==row['work_sensitivity_0'] and charged(row['work'],32)==row['work_sensitivity_32'];assert charged(row['null_work'])==row['null_analysis_work'];assert row['total_steps']==row['natural_steps']+row['base_steps'];assert row['max_extra_terms']<=row['base_budget'];assert row['base_steps']==row['base_budget']
 previous_digest=hashlib.sha256(a.previous.read_bytes()).hexdigest()
 if previous_digest!=PREVIOUS_SHA256:raise SystemExit('previous analysis digest mismatch')
 previous=json.loads(a.previous.read_text());old={(r['bits'],r['seed'],r['arm']):r for r in previous['rows'] if r['arm'] in ['d0w','p8w']};new={(r['bits'],r['seed'],r['arm']):r for r in rows if r['arm'] in ['d0w','p8w'] and r.get('work')};mismatches=[]
 fields=['producer_work','independent_replay_work','complete_work','work','work_sensitivity_0','work_sensitivity_32','rank','independent','duplicates','trivial','accepted_edges','unique_edges','recovered','correct','complete','graph','signed_graph','nulls','null_work','natural_partials','total_extra_terms','total_steps','natural_steps','base_steps','max_extra_terms']
 for key in sorted(old):
  if key not in new:mismatches.append({'full_cell':key,'missing':True});continue
  changed=[f for f in fields if old[key].get(f)!=new[key].get(f)]
  if changed:mismatches.append({'full_cell':key,'fields':changed})
 pairs=[('d0w','d0x'),('p8w','p8x')]
 for full,closure in pairs:
  for bits in sorted({r['bits'] for r in rows}):
   for seed in [11,23,37]:
    f=new.get((bits,seed,full));c=next((r for r in rows if r['arm']==closure and r['bits']==bits and r['seed']==seed and r.get('work')),None)
    if f is None or c is None:mismatches.append({'closure_pair':[bits,seed,full],'missing':True});continue
    changed=[k for k in ['producer_work','rank','independent','duplicates','trivial','accepted_edges','unique_edges','recovered','correct','graph','signed_graph','nulls','null_work','natural_partials','total_extra_terms','total_steps','natural_steps','base_steps','max_extra_terms'] if f.get(k)!=c.get(k)]
    if changed:mismatches.append({'closure_pair':[bits,seed,full],'fields':changed})
    if (a.run/f'b{bits}-s{seed}-{full}.replay.json').read_bytes()!=(a.run/f'b{bits}-s{seed}-{closure}.replay.json').read_bytes():mismatches.append({'closure_pair':[bits,seed,full],'replay_document':True})
 reproduction={'status':'PASS' if not mismatches and len(new)==48 else 'FAIL','full_cells':len(new),'closure_pairs':48,'mismatches':mismatches,'previous_sha256':previous_digest}
 if reproduction['status']!='PASS':raise SystemExit('full/closure reproduction failed; comparisons suppressed')
 points=defaultdict(list)
 for row in rows:
  if row['admitted']:points[row['arm']].append((row['b'],row['complete_work']))
 fits={arm:fit(v) for arm,v in points.items()};by={arm:{(r['bits'],r['seed']):r for r in rows if r['arm']==arm and r['admitted']} for arm in ['d0w','p8w','d0x','p8x']};comparisons={};aggregates={};transitions={}
 for full,closure in pairs:
  name=f'{closure}_vs_{full}';keys=sorted(set(by[closure])&set(by[full]));comparisons[name]=paired([(by[closure][k]['complete_work'],by[full][k]['complete_work']) for k in keys]);cw=sum(by[closure][k]['complete_work'] for k in keys);fw=sum(by[full][k]['complete_work'] for k in keys);cr=sum(charged(by[closure][k]['independent_replay_work']) for k in keys);fr=sum(charged(by[full][k]['independent_replay_work']) for k in keys);aggregates[name]={'pairs':len(keys),'full_work':fw,'closure_work':cw,'saved_work':fw-cw,'ratio':cw/fw,'full_replay_work':fr,'closure_replay_work':cr,'replay_saved':fr-cr}
  all_keys=sorted({(r['bits'],r['seed']) for r in rows if r['arm'] in [full,closure]});full_admitted={(r['bits'],r['seed']) for r in rows if r['arm']==full and r['admitted']};closure_admitted={(r['bits'],r['seed']) for r in rows if r['arm']==closure and r['admitted']};transitions[name]={'newly_admitted_closure':sorted(list(closure_admitted-full_admitted)),'newly_censored_closure':sorted(list(full_admitted-closure_admitted)),'both_censored':sorted([k for k in all_keys if k not in full_admitted and k not in closure_admitted])}
 censored=[{'bits':r['bits'],'seed':r['seed'],'arm':r['arm'],'complete_work':r.get('complete_work')} for r in rows if not r['admitted']]
 result={'schema':'wide-window-replay-fit/v1','claim_status':'[pcc:unverified]','admission':'width-4/width-8 closed-relation and target replay; exact work, cap, clean repeats, zero inversions, one-time G/Q table setup','reproduction':reproduction,'fits':fits,**comparisons,'paired_aggregate':aggregates,'cap_transitions':transitions,'censored_cells':censored,'rows':rows};a.out.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
 lines=['# Width-8 closed-relation replay results','','All outcomes are `[pcc:unverified]`. Only admitted matched cells enter paired ratios.',f"Reproduction: {reproduction['status']}.",'', '| bits | seed | arm | B | rank | producer work | replay work | total work | mode | admitted |','|---:|---:|---|---:|---:|---:|---:|---:|---|---|']
 for r in sorted(rows,key=lambda x:(x['bits'],x['seed'],x['arm'])):lines.append(f"| {r['bits']} | {r['seed']} | {r['arm']} | {r.get('b')} | {r.get('rank')} | {charged(r['producer_work'])} | {charged(r['independent_replay_work'])} | {r.get('complete_work')} | {r['replay']['mode']} | {r['admitted']} |")
 a.out.with_suffix('.md').write_text('\n'.join(lines)+'\n');visuals(result,a.out);print(json.dumps({'reproduction':reproduction,'fits':fits,'comparisons':comparisons,'paired_aggregate':aggregates,'cap_transitions':transitions},indent=2))
if __name__=='__main__':main()
