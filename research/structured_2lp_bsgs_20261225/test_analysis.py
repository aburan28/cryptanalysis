#!/usr/bin/env python3
import importlib.util
import unittest
from pathlib import Path

SPEC = importlib.util.spec_from_file_location("structured_fit", Path(__file__).with_name("fit_results.py"))
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


class AnalysisTests(unittest.TestCase):
    def complete_row(self):
        return {
            "complete": True,
            "correct": True,
            "rank": 5,
            "b": 4,
            "repeatable": True,
            "replay_repeatable": True,
            "timed_out": False,
            "complete_work": 100,
            "failed_replay": 0,
            "failed_partial_replay": 0,
            "replay": {
                "failed": 0,
                "partials_failed": 0,
                "target_replayed": True,
                "replayed": 3,
                "relations": 3,
                "partials_replayed": 2,
                "partials": 2,
            },
        }

    def test_admission_rejects_each_independent_defect(self):
        row = self.complete_row()
        self.assertTrue(MODULE.admitted(row))
        for key, value in [("complete", False), ("rank", 4), ("correct", False), ("complete_work", 100_000_001), ("repeatable", False), ("replay_repeatable", False), ("timed_out", True)]:
            changed = dict(row)
            changed[key] = value
            self.assertFalse(MODULE.admitted(changed), key)

    def test_sign_test_and_median(self):
        result = MODULE.paired_summary([(1, 2), (2, 3), (3, 4), (5, 2), (1, 1)])
        self.assertEqual(result["candidate_lower"], 3)
        self.assertEqual(result["candidate_higher"], 1)
        self.assertEqual(result["ties"], 1)
        self.assertEqual(result["two_sided_sign_p"], 0.625)

    def test_fit_recovers_power(self):
        result = MODULE.fit([(2, 4), (3, 9), (4, 16), (5, 25)])
        self.assertAlmostEqual(result["exponent"], 2.0)


if __name__ == "__main__":
    unittest.main()
