import hashlib
import importlib.util
import json
import sys
import unittest
from pathlib import Path


ROOT = Path(__file__).parents[1]
SPEC = importlib.util.spec_from_file_location(
    "p224_symbolic_tian_graph",
    ROOT / "src" / "p224_symbolic_tian_graph.py",
)
graph = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules["p224_symbolic_tian_graph"] = graph
SPEC.loader.exec_module(graph)


class P224SymbolicTianGraphTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.path = ROOT / "artifacts" / "p224_symbolic_tian_graph.json"
        cls.artifact = json.loads(cls.path.read_text())

    def test_artifact_profiles_and_boundaries(self):
        artifact = self.artifact
        self.assertEqual(
            artifact["format"],
            "nist-p224-symbolic-tian-graph-presentation-v1",
        )
        self.assertEqual(artifact["curve"], "P-224")
        self.assertEqual(artifact["standing"], "producer-unverified")
        self.assertEqual(artifact["line_numerator_count"], 54)
        self.assertEqual(artifact["fixture_replay"]["sample_count"], 19)
        self.assertTrue(all(artifact["checks"].values()))
        self.assertEqual(
            [row["term_count"] for row in artifact["theta_numerators"]],
            [112] * 8,
        )
        self.assertEqual(
            [row["source_weighted_degree"] for row in artifact["theta_numerators"]],
            [18] * 8,
        )
        self.assertEqual(
            [
                row["source_weighted_degree_upper_bound"]
                for row in artifact["source_kummer_coordinates"]["profiles"]
            ],
            [54] * 8,
        )
        presentation = artifact["main_chart_graph_presentation"]
        self.assertEqual(len(presentation["cross_relations"]), 7)
        self.assertEqual(
            presentation["localization_factors"],
            ["disc(U)", "v2", "h0(s,v)", "G0(source)"],
        )
        self.assertFalse(presentation["expanded_groebner_saturation_computed"])
        self.assertFalse(
            presentation["elimination_to_six_rational_coordinates_computed"]
        )
        self.assertFalse(presentation["generic_sign_selected"])
        self.assertTrue(artifact["symbolic_source_kummer_verified"])
        self.assertTrue(artifact["factorized_main_chart_graph_presented"])
        self.assertFalse(artifact["symbolic_global_map_verified"])
        self.assertFalse(artifact["polarized_dual_composition_verified"])
        self.assertFalse(artifact["complexity_reduction_established"])
        self.assertFalse(any(artifact["exceptional_atlas"].values()))

    def test_input_hashes_are_current(self):
        for name, expected in self.artifact["input_sha256"].items():
            path = ROOT / (name if name.endswith(".md") else f"artifacts/{name}")
            self.assertEqual(hashlib.sha256(path.read_bytes()).hexdigest(), expected)

    def test_exact_replay(self):
        replay = graph.build_certificate(
            ROOT / "artifacts" / "p224_destination_weil_bridge.json",
            ROOT / "artifacts" / "p224_additive_source_fixtures.json",
            ROOT / "artifacts" / "p224_interpolation_source_fixtures.json",
            ROOT / "artifacts" / "p224_weight_four_rational_source_fixtures.json",
            ROOT / "artifacts" / "p224_additive_tian_systems.json",
            ROOT / "artifacts" / "p224_interpolation_tian_systems.json",
            ROOT / "artifacts" / "p224_weight_four_rational_tian_systems.json",
            ROOT / "artifacts" / "p224_weight_four_rational_interpolation.json",
            ROOT / "SYMBOLIC_GRAPH_PROTOCOL.md",
        )
        self.assertEqual(replay, self.artifact)


if __name__ == "__main__":
    unittest.main()
