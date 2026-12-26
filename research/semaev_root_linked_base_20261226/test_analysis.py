import contextlib,copy,hashlib,io,json,sys,tempfile,unittest
from pathlib import Path
from unittest import mock
import fit_results
from fit_results import admitted,added,fit,paired,process_clean,replay_reproduction_changes
class AnalysisTests(unittest.TestCase):
 def row(self,arm='d0bl'):
  producer={'fp_mul':40,'fp_inv':2,'scalar_ops':7};independent={'fp_mul':10,'fp_inv':0,'scalar_ops':0};work=added(producer,independent);null={'fp_mul':0,'fp_inv':0,'scalar_ops':0}
  return {'schema':'test-row/v1','arm':arm,'bits':12,'seed':11,'p':2851,'r':2887,'b':10,'pool_size':14,'pair_table_entries':20,'accepted_edges':7,'unique_edges':6,'rank':11,'independent':10,'duplicates':1,'trivial':0,'failed_replay':0,'failed_partial_replay':0,'recovered':9,'correct':True,'complete':True,'clean_process':True,'repeatable':True,'replay_repeatable':True,'timed_out':False,'complete_work':fit_results.charged(work),'work_sensitivity_0':fit_results.charged(work,0),'work_sensitivity_32':fit_results.charged(work,32),'null_analysis_work':0,'work':work,'producer_work':producer,'independent_replay_work':independent,'null_work':null,'graph':None,'signed_graph':None,'nulls':None,'replay':{'mode':'wide_windowed_closed_relations','window_table_additions':508,'failed':0,'partials_failed':0,'target_replayed':True,'replayed':4,'relations':4,'partials_replayed':0,'partial_candidates_not_replayed':7,'partials':7,'extra_terms':0,'extra_terms_replayed':0,'independent_work':copy.deepcopy(independent)},'base_period':0,'base_budget':0,'total_steps':8,'natural_steps':8,'base_steps':0,'natural_partials':7,'total_extra_terms':0,'max_extra_terms':0,'candidate_batches':8 if arm in fit_results.ARMS else 0}
 def test_admission_mutations(self):
  row=self.row();self.assertTrue(admitted(row))
  for path,value in [(('complete',),False),(('clean_process',),False),(('rank',),10),(('complete_work',),100_000_001),(('independent_replay_work',),{'fp_mul':0,'fp_inv':0}),(('replay','extra_terms_replayed'),2),(('replay','failed'),1),(('replay','target_replayed'),False),(('candidate_batches',),0),(('candidate_batches',),9)]:
   changed=copy.deepcopy(row)
   if len(path)==1:changed[path[0]]=value
   else:changed[path[0]][path[1]]=value
   self.assertFalse(admitted(changed),path)
  changed=self.row();del changed['independent_replay_work']['fp_inv'];self.assertFalse(admitted(changed))
  changed=self.row('d0bt');self.assertTrue(admitted(changed));changed['candidate_batches']=0;self.assertFalse(admitted(changed))
 def test_process_clean(self):
  raw={'runs':[{'exit_code':0,'timed_out':False,'report':{}},{'exit_code':0,'timed_out':False,'report':{}}]};self.assertTrue(process_clean(raw))
  for index,field,value in [(0,'exit_code',1),(1,'timed_out',True),(1,'report',None)]:
   changed=copy.deepcopy(raw);changed['runs'][index][field]=value;self.assertFalse(process_clean(changed))
  self.assertFalse(process_clean({'runs':raw['runs'][:1]}))
 def test_add_fit_and_sign(self):
  self.assertEqual(added({'fp_mul':2,'fp_inv':3},{'fp_mul':5,'fp_inv':7}),{'fp_mul':7,'fp_inv':10})
  self.assertAlmostEqual(fit([(2,8),(4,32),(8,128)])['exponent'],2.0)
  result=paired([(2,4),(3,3),(8,4)]);self.assertEqual((result['candidate_lower'],result['candidate_higher'],result['ties']),(1,1,1));self.assertEqual(result['median_ratio'],1.0);self.assertEqual(result['median_saved_work'],0.0)
 def test_replay_reproduction_allows_only_additive_diagnostics(self):
  old={'replayed':4,'independent_work':{'fp_mul':10}};new={**old,'mode':'full','window_table_additions':0}
  self.assertEqual(replay_reproduction_changes(old,new),[])
  new['replayed']=3;self.assertEqual(replay_reproduction_changes(old,new),['replay.replayed'])
 def test_capped_candidate_preserves_other_comparison_and_transition(self):
  reports={arm:self.row(arm) for arm in fit_results.ARMS};capped=reports['d0bl'];capped['producer_work']['fp_mul']=fit_results.CAP;capped['work']=added(capped['producer_work'],capped['independent_replay_work']);capped['complete_work']=fit_results.charged(capped['work']);capped['work_sensitivity_0']=fit_results.charged(capped['work'],0);capped['work_sensitivity_32']=fit_results.charged(capped['work'],32);capped['complete']=False
  with tempfile.TemporaryDirectory(dir=Path(__file__).parent) as temporary:
   run=Path(temporary)/'run';run.mkdir();old=[]
   with (run/'rows.jsonl').open('w') as handle:
    for arm,report in reports.items():
     raw={'cell':{'bits':12,'seed':11,'arm':arm},'runs':[{'exit_code':0,'timed_out':False,'report':copy.deepcopy(report)},{'exit_code':0,'timed_out':False,'report':copy.deepcopy(report)}],'mathematical_json_equal':True,'replay_json_equal':True};handle.write(json.dumps(raw)+'\n')
     (run/f'b12-s11-{arm}.replay.json').write_text('same-'+('d0bt' if arm in ('d0bt','d0bl') else 'p8bt'))
     if arm in ('d0bt','p8bt'):
      baseline=copy.deepcopy(report);del baseline['candidate_batches'];old.append(baseline)
   baseline_path=Path(temporary)/'baseline.json';baseline_path.write_text(json.dumps({'rows':old}));fit_results.BASELINE_SHA256=hashlib.sha256(baseline_path.read_bytes()).hexdigest();out=Path(temporary)/'analysis/results.json'
   with mock.patch.object(sys,'argv',['fit_results.py',str(run),'--smoke','--baseline',str(baseline_path),'--out',str(out)]),contextlib.redirect_stdout(io.StringIO()):fit_results.main()
   result=json.loads(out.read_text());self.assertEqual(result['reproduction']['status'],'PASS');self.assertEqual(result['parity']['status'],'PASS');self.assertEqual(result['parity']['pairs'],1);self.assertEqual(result['paired_comparisons']['d0bl_vs_d0bt']['pairs'],0);self.assertEqual(result['paired_comparisons']['p8bl_vs_p8bt']['pairs'],1);self.assertEqual(result['paired_aggregate']['p8bl_vs_p8bt']['scalar_ratio'],1.0);self.assertEqual(len(result['cap_transitions']),1);transition=result['cap_transitions'][0];self.assertEqual((transition['candidate'],transition['candidate_admitted'],transition['reference_admitted']),('d0bl',False,True))
 def test_missing_first_candidate_report_is_censored_without_suppressing_other_pair(self):
  reports={arm:self.row(arm) for arm in fit_results.ARMS}
  with tempfile.TemporaryDirectory(dir=Path(__file__).parent) as temporary:
   run=Path(temporary)/'run';run.mkdir();old=[]
   with (run/'rows.jsonl').open('w') as handle:
    for arm,report in reports.items():
     runs=[{'exit_code':None,'timed_out':True,'report':None},{'exit_code':0,'timed_out':False,'report':copy.deepcopy(report)}] if arm=='d0bl' else [{'exit_code':0,'timed_out':False,'report':copy.deepcopy(report)},{'exit_code':0,'timed_out':False,'report':copy.deepcopy(report)}]
     raw={'cell':{'bits':12,'seed':11,'arm':arm},'runs':runs,'mathematical_json_equal':arm!='d0bl','replay_json_equal':True};handle.write(json.dumps(raw)+'\n')
     (run/f'b12-s11-{arm}.replay.json').write_text('same-'+('d0bt' if arm in ('d0bt','d0bl') else 'p8bt'))
     if arm in ('d0bt','p8bt'):
      baseline=copy.deepcopy(report);del baseline['candidate_batches'];old.append(baseline)
   baseline_path=Path(temporary)/'baseline.json';baseline_path.write_text(json.dumps({'rows':old}));fit_results.BASELINE_SHA256=hashlib.sha256(baseline_path.read_bytes()).hexdigest();out=Path(temporary)/'analysis/results.json'
   with mock.patch.object(sys,'argv',['fit_results.py',str(run),'--smoke','--baseline',str(baseline_path),'--out',str(out)]),contextlib.redirect_stdout(io.StringIO()):fit_results.main()
   result=json.loads(out.read_text());self.assertEqual(result['reproduction']['status'],'PASS');self.assertEqual(result['reproduction']['cells'],3);self.assertEqual(result['parity']['status'],'PASS');self.assertEqual(result['parity']['pairs'],1);self.assertEqual(result['paired_comparisons']['d0bl_vs_d0bt']['pairs'],0);self.assertEqual(result['paired_comparisons']['p8bl_vs_p8bt']['pairs'],1);self.assertEqual(len(result['cap_transitions']),1)
   censored=next(r for r in result['censored_cells'] if r['arm']=='d0bl');self.assertIsNone(censored['complete_work']);self.assertTrue(censored['timed_out'])
 def test_missing_first_baseline_report_is_censored_without_suppressing_other_pair(self):
  reports={arm:self.row(arm) for arm in fit_results.ARMS}
  with tempfile.TemporaryDirectory(dir=Path(__file__).parent) as temporary:
   run=Path(temporary)/'run';run.mkdir();old=[]
   with (run/'rows.jsonl').open('w') as handle:
    for arm,report in reports.items():
     runs=[{'exit_code':None,'timed_out':True,'report':None},{'exit_code':0,'timed_out':False,'report':copy.deepcopy(report)}] if arm=='d0bt' else [{'exit_code':0,'timed_out':False,'report':copy.deepcopy(report)},{'exit_code':0,'timed_out':False,'report':copy.deepcopy(report)}]
     raw={'cell':{'bits':12,'seed':11,'arm':arm},'runs':runs,'mathematical_json_equal':arm!='d0bt','replay_json_equal':True};handle.write(json.dumps(raw)+'\n')
     (run/f'b12-s11-{arm}.replay.json').write_text('same-'+('d0bt' if arm in ('d0bt','d0bl') else 'p8bt'))
     if arm in ('d0bt','p8bt'):
      baseline=copy.deepcopy(report);del baseline['candidate_batches'];old.append(baseline)
   baseline_path=Path(temporary)/'baseline.json';baseline_path.write_text(json.dumps({'rows':old}));fit_results.BASELINE_SHA256=hashlib.sha256(baseline_path.read_bytes()).hexdigest();out=Path(temporary)/'analysis/results.json'
   with mock.patch.object(sys,'argv',['fit_results.py',str(run),'--smoke','--baseline',str(baseline_path),'--out',str(out)]),contextlib.redirect_stdout(io.StringIO()):fit_results.main()
   result=json.loads(out.read_text());self.assertEqual(result['reproduction']['status'],'PASS');self.assertEqual(result['reproduction']['cells'],3);self.assertEqual(result['reproduction']['mismatches'],[]);self.assertEqual(result['parity']['status'],'PASS');self.assertEqual(result['parity']['pairs'],1);self.assertEqual(result['paired_comparisons']['d0bl_vs_d0bt']['pairs'],0);self.assertEqual(result['paired_comparisons']['p8bl_vs_p8bt']['pairs'],1);self.assertEqual(len(result['cap_transitions']),1)
   transition=result['cap_transitions'][0];self.assertEqual((transition['candidate_admitted'],transition['reference_admitted']),(True,False));censored=next(r for r in result['censored_cells'] if r['arm']=='d0bt');self.assertIsNone(censored['complete_work']);self.assertTrue(censored['timed_out'])
if __name__=='__main__':unittest.main()
