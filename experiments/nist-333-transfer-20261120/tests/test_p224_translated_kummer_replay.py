import hashlib
import importlib.util
import json
import sys
import unittest
from pathlib import Path


ROOT = Path(__file__).parents[1]
SPEC = importlib.util.spec_from_file_location(
    "p224_translated_kummer_replay",
    ROOT / "src" / "p224_translated_kummer_replay.py",
)
replay = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules["p224_translated_kummer_replay"] = replay
SPEC.loader.exec_module(replay)


class TranslatedKummerReplayTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.artifact = json.loads(
            (ROOT / "artifacts" / "p224_translated_kummer_replay.json").read_text()
        )

    def test_counts_checks_and_boundaries(self):
        artifact = self.artifact
        self.assertEqual(artifact["format"], "nist-p224-translated-kummer-replay-v1")
        self.assertEqual(artifact["curve"], "P-224")
        self.assertEqual(artifact["standing"], "producer-unverified")
        certificate = artifact["translated_kummer_certificate"]
        self.assertEqual(certificate["fixture_count"], 23)
        self.assertEqual(certificate["source_candidate_translation_count"], 46)
        self.assertEqual(certificate["neighbor_sign_comparison_count"], 92)
        self.assertEqual(len(certificate["fixtures"]), 23)
        self.assertTrue(all(artifact["checks"].values()))
        self.assertTrue(artifact["finite_translated_kummer_replay_verified"])
        for boundary in (
            "generic_two_lift_structure_verified",
            "symbolic_translated_kummer_formula_verified",
            "exceptional_fibers_verified",
            "selected_kernel_verified",
            "polarized_dual_composition_verified",
            "complexity_reduction_established",
        ):
            self.assertFalse(artifact[boundary])

    def test_each_fixture_selects_one_source_and_positive_neighbor_sign(self):
        for fixture in self.artifact["translated_kummer_certificate"]["fixtures"]:
            self.assertTrue(fixture["unique_kummer_match"])
            self.assertTrue(fixture["selected_source_and_neighbor_match"])
            self.assertEqual(len(fixture["accepted_source_candidates"]), 1)
            matched = [
                row
                for row in fixture["candidate_translations"]
                if row["neighbor_matches"]
            ]
            self.assertEqual(len(matched), 1)
            self.assertEqual(
                matched[0]["source_candidate_sha256"],
                matched[0]["expected_source_selected_sha256"],
            )
            self.assertEqual(
                matched[0]["neighbor_matches"],
                [matched[0]["expected_neighbor_selected_sha256"]],
            )

    def test_isolated_fixture_uses_negative_combined_anchor(self):
        fixture = next(
            row
            for row in self.artifact["translated_kummer_certificate"]["fixtures"]
            if row["fixture"] == "two_P_plus_two_Q_plus_R"
        )
        self.assertEqual(fixture["anchor"], "P_plus_Q_plus_R")
        self.assertEqual(fixture["anchor_sign"], -1)
        self.assertEqual(fixture["neighbor"], "P_plus_Q")

    def test_mutations_are_arithmetically_rejected(self):
        controls = self.artifact["mutation_controls"]
        self.assertEqual(len(controls), 3)
        self.assertTrue(all(row["rejected"] for row in controls.values()))
        self.assertEqual(
            controls["P_neighbor_advanced_from_two_P_to_three_P"]
            ["kummer_matching_source_candidates"],
            [],
        )
        for name in (
            "P_anchor_sign_flipped_neighbor_held_at_two_P",
            "isolated_anchor_flipped_neighbor_held_at_P_plus_Q",
        ):
            row = controls[name]
            self.assertTrue(row["unique_kummer_match"])
            self.assertFalse(row["selected_source_and_neighbor_match"])

    def test_input_hashes_are_current(self):
        for name, expected in self.artifact["input_sha256"].items():
            path = ROOT / name if name.endswith(".md") else ROOT / "artifacts" / name
            self.assertEqual(hashlib.sha256(path.read_bytes()).hexdigest(), expected)

    def test_decision_helper_rejects_inverse_source_selection(self):
        selected = "selected"
        rows = [
            {
                "source_candidate_sha256": selected,
                "neighbor_matches": [],
                "expected_neighbor_selected_sha256": "neighbor",
            },
            {
                "source_candidate_sha256": "alternate",
                "neighbor_matches": ["neighbor-inverse"],
                "expected_neighbor_selected_sha256": "neighbor",
            },
        ]
        decision = replay.decide_candidate(rows, selected)
        self.assertTrue(decision["unique_kummer_match"])
        self.assertFalse(decision["selected_source_and_neighbor_match"])


if __name__ == "__main__":
    unittest.main()
