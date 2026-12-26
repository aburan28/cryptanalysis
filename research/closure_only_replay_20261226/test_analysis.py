import copy,unittest
from fit_results import admitted,added,fit,paired,process_clean
class AnalysisTests(unittest.TestCase):
 def row(self,arm='p8'):
  return {'arm':arm,'complete':True,'clean_process':True,'repeatable':True,'replay_repeatable':True,'timed_out':False,'complete_work':100,'rank':11,'b':10,'correct':True,'failed_replay':0,'failed_partial_replay':0,'total_extra_terms':3,'independent_replay_work':{'fp_mul':1,'fp_inv':0},'replay':{'mode':'full','failed':0,'partials_failed':0,'target_replayed':True,'replayed':4,'relations':4,'partials_replayed':7,'partials':7,'partial_candidates_not_replayed':0,'extra_terms':3,'extra_terms_replayed':3}}
 def test_mode_admission(self):
  full=self.row();self.assertTrue(admitted(full))
  closure=self.row('p8c');closure['replay'].update({'mode':'closed_relations','partials_replayed':0,'partial_candidates_not_replayed':7,'extra_terms_replayed':0});self.assertTrue(admitted(closure))
  for row,path,value in [(full,('replay','partials_replayed'),6),(full,('replay','mode'),'closed_relations'),(closure,('replay','partial_candidates_not_replayed'),6),(closure,('replay','extra_terms_replayed'),3),(closure,('replay','mode'),'full'),(closure,('independent_replay_work','fp_mul'),0),(closure,('complete_work',),100_000_001),(closure,('replay','target_replayed'),False)]:
   changed=copy.deepcopy(row)
   if len(path)==1:changed[path[0]]=value
   else:changed[path[0]][path[1]]=value
   self.assertFalse(admitted(changed),path)
 def test_process_clean(self):
  raw={'runs':[{'exit_code':0,'timed_out':False,'report':{}},{'exit_code':0,'timed_out':False,'report':{}}]};self.assertTrue(process_clean(raw))
  for index,field,value in [(0,'exit_code',1),(1,'timed_out',True),(1,'report',None)]:
   changed=copy.deepcopy(raw);changed['runs'][index][field]=value;self.assertFalse(process_clean(changed))
  self.assertFalse(process_clean({'runs':raw['runs'][:1]}))
 def test_add_fit_and_sign(self):
  self.assertEqual(added({'fp_mul':2,'fp_inv':3},{'fp_mul':5,'fp_inv':7}),{'fp_mul':7,'fp_inv':10})
  self.assertAlmostEqual(fit([(2,8),(4,32),(8,128)])['exponent'],2.0)
  result=paired([(2,4),(3,3),(8,4)]);self.assertEqual((result['candidate_lower'],result['candidate_higher'],result['ties']),(1,1,1));self.assertEqual(result['median_ratio'],1.0)
if __name__=='__main__':unittest.main()
