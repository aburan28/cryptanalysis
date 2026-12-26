import importlib.util,json,sys,unittest
from pathlib import Path
ROOT=Path(__file__).parents[1]
def module(name):
 s=importlib.util.spec_from_file_location(name,ROOT/"src"/f"{name}.py");m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
class FullDescentTests(unittest.TestCase):
 def test_artifact_gates(self):
  x=json.loads((ROOT/"artifacts"/"p256_full_bitangents.json").read_text());self.assertEqual(x["distinct_projective_line_count"],28);self.assertTrue(x["all_28_theta_characteristics_assigned"]);d=x["frobenius_descent"];self.assertTrue(d["all_28_labeled_line_correspondences"]);self.assertTrue(d["quartic_pullback_proportional"]);self.assertTrue(d["projective_cocycle_scalar_identity"]);h=d["hilbert_90_descent"];self.assertTrue(h["hilbert_90_equation_verified"]);self.assertTrue(h["exact_coordinate_round_trip_verified"]);self.assertTrue(h["projectively_smooth_over_algebraic_closure"])
 def test_rational_divisor_base(self):
  x=module("p256_jacobian_prerequisites").build_certificate();self.assertTrue(x["verification"]["all_checks_pass"]);self.assertEqual(x["rational_bitangent"]["intersection_divisor"],"2*P1 + 2*P2");self.assertEqual(len(x["points"]),2)
 def test_symmetric_lift_rank(self):
  x=module("symmetric_lift_space").build_certificate();self.assertTrue(x["all_rank_112"]);self.assertTrue(x["all_kernel_dimension_8"]);self.assertTrue(all(v["all_kernel_vectors_vanish_on_pairwise_diagonal"] for v in x["curves"].values()))
if __name__=="__main__":unittest.main()
