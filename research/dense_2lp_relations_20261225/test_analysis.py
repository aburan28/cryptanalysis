#!/usr/bin/env python3
import unittest

import fit_results


def clean_row():
    return {
        "arm": "dense2lp",
        "bits": 12,
        "seed": 11,
        "b": 15,
        "rank": 16,
        "complete": True,
        "repeatable": True,
        "replay_repeatable": True,
        "timed_out": False,
        "complete_work": 1000,
        "correct": True,
        "failed_replay": 0,
        "failed_partial_replay": 0,
        "replay": {
            "failed": 0,
            "partials_failed": 0,
            "target_replayed": True,
            "relations": 1,
            "replayed": 1,
            "partials": 0,
            "partials_replayed": 0,
        },
    }


class AdmissionTest(unittest.TestCase):
    def test_clean_row_and_mutations(self):
        row = clean_row()
        self.assertTrue(fit_results.admitted(row))
        mutations = {
            "complete": False,
            "repeatable": False,
            "replay_repeatable": False,
            "timed_out": True,
            "complete_work": fit_results.WORK_CAP + 1,
            "rank": 15,
            "correct": None,
            "failed_replay": 1,
            "failed_partial_replay": 1,
        }
        for key, value in mutations.items():
            with self.subTest(key=key):
                self.assertFalse(fit_results.admitted({**row, key: value}))
        for key, value in (("failed", 1), ("partials_failed", 1), ("target_replayed", False), ("replayed", 0), ("partials_replayed", 1)):
            with self.subTest(replay=key):
                self.assertFalse(fit_results.admitted({**row, "replay": {**row["replay"], key: value}}))


if __name__ == "__main__":
    unittest.main()
