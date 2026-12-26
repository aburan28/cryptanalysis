#!/usr/bin/env python3
import json
import tempfile
import unittest
from pathlib import Path

import combine_runs
import fit_results


def manifest():
    return {
        "schema": combine_runs.RUN_SCHEMA,
        "binary_sha256": "b" * 64,
        "protocol_sha256": "p" * 64,
        "seeds_sha256": "s" * 64,
        "work_cap": combine_runs.WORK_CAP,
    }


def report():
    return {
        "schema": combine_runs.ROW_SCHEMA,
        "run_schema": combine_runs.RUN_SCHEMA,
        "arm": "semaev_slice",
        "trace_variant": "s3_on_curve_factored_v2",
        "bits": 16,
        "seed": 11,
        "beta": 1 / 3,
        "b": 40,
        "rank": 41,
        "indep_rank": 41,
        "status": "complete",
        "complete": True,
        "cap": combine_runs.WORK_CAP,
        "cap_exceeded": False,
        "candidate_generation_defect": False,
        "la_status": "ok",
        "failed_replay": 0,
        "correct": True,
        "multipoint_mismatches": 0,
        "identity_control_pass": True,
        "collection_work": 90,
        "la_work": 10,
        "total_work": 100,
        "independent_replay_work": 20,
        "factor_base_reconstruction_work": 5,
        "final_target_replay_work": 5,
        "work": {
            "fp_mul": 50,
            "fp_sqr": 20,
            "fp_add": 11,
            "fp_inv": 1,
            "scalar_ops": 4,
            "hash_ops": 3,
            "bucket_probes": 2,
            "filter_ops": 5,
        },
        "replay": {
            "factor_base_reconstructed": True,
            "target_replayed": True,
            "cap_exceeded": False,
            "failed": 0,
            "replayed": 4,
            "relations": 4,
        },
        **{key: manifest()[key] for key in ("binary_sha256", "protocol_sha256", "seeds_sha256")},
    }


class AnalysisGuardsTest(unittest.TestCase):
    def test_clean_report_rejects_cap_replay_and_defects(self):
        value = report()
        self.assertTrue(combine_runs.clean_report(value, manifest()))
        for key, invalid in (("cap_exceeded", True), ("failed_replay", 1),
                             ("candidate_generation_defect", True), ("la_status", "exhausted_attempts")):
            changed = {**value, key: invalid}
            self.assertFalse(combine_runs.clean_report(changed, manifest()))
        changed = {**value, "total_work": combine_runs.WORK_CAP + 1}
        self.assertFalse(combine_runs.clean_report(changed, manifest()))

    def test_clean_report_recomputes_counters_and_replay_work(self):
        value = report()
        changed = dict(value)
        changed.pop("work")
        self.assertFalse(combine_runs.clean_report(changed, manifest()))
        for key in ("fp_mul", "fp_sqr", "fp_inv", "scalar_ops", "hash_ops", "bucket_probes", "filter_ops"):
            missing = dict(value["work"])
            missing.pop(key)
            self.assertFalse(combine_runs.clean_report({**value, "work": missing}, manifest()), key)
            changed = {**value, "work": {**value["work"], key: value["work"][key] + 1}}
            self.assertFalse(combine_runs.clean_report(changed, manifest()), key)
        changed = {
            **value,
            "total_work": combine_runs.WORK_CAP + 1,
            "collection_work": combine_runs.WORK_CAP + 1,
            "la_work": 0,
            "work": {
                "fp_mul": combine_runs.WORK_CAP + 1,
                "fp_sqr": 0,
                "fp_add": 0,
                "fp_inv": 0,
                "scalar_ops": 0,
                "hash_ops": 0,
                "bucket_probes": 0,
                "filter_ops": 0,
            },
        }
        self.assertFalse(combine_runs.clean_report(changed, manifest()))
        for key in ("independent_replay_work", "factor_base_reconstruction_work", "final_target_replay_work"):
            self.assertFalse(combine_runs.clean_report({**value, key: 0}, manifest()), key)
        self.assertFalse(combine_runs.clean_report({**value, "independent_replay_work": 10}, manifest()))
        self.assertFalse(combine_runs.clean_report({**value, "collection_work": 19, "la_work": 81}, manifest()))

    def test_load_accepts_paired_timeout_rows(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)
            metadata = {
                **manifest(),
                "repeatability": True,
            }
            (path / "manifest.json").write_text(json.dumps(metadata))
            raw = {
                "cell": {"bits": 16, "seed": 11, "beta": 1 / 3, "arm": "pair"},
                "runs": [
                    {"repeat_index": 0, "report": None, "timed_out": True, "exit_code": None},
                    {"repeat_index": 1, "report": None, "timed_out": True, "exit_code": None},
                ],
            }
            (path / "rows.jsonl").write_text(json.dumps(raw) + "\n")
            rows, _, _ = combine_runs.load([path])
            self.assertEqual(len(rows), 1)

    def test_stale_trace_and_schema_are_rejected(self):
        raw = {"cell": {"bits": 16, "seed": 11, "beta": 1 / 3, "arm": "semaev"}}
        for key, invalid in (("schema", "quasilinear-relations-row/v2"),
                             ("trace_variant", "s3_generic_sqrt_v1")):
            with self.assertRaises(ValueError):
                combine_runs.validate_report(raw, {**report(), key: invalid}, manifest())

    def test_timeout_censoring_uses_matching_cell_metadata(self):
        rows = [
            {"bits": 16, "seed": 11, "beta": 1 / 3, "arm": "multipoint", "b": None},
            {"bits": 16, "seed": 11, "beta": 1 / 3, "arm": "pair", "b": 40,
             "r": 62003, "eligible_sub_rho": True},
        ]
        fit_results.fill_missing_cell_metadata(rows)
        self.assertEqual(rows[0]["b"], 40)
        self.assertEqual(rows[0]["r"], 62003)
        self.assertTrue(rows[0]["eligible_sub_rho"])

    def test_no_positive_any_cell_decision(self):
        records = []
        for index in range(6):
            pair = {"arm": "pair", "bits": 16, "seed": index, "beta": 1 / 3,
                    "admitted": True, "cap": combine_runs.WORK_CAP, "total_work": 100}
            candidate = {**pair, "arm": "semaev", "total_work": 90 if index == 0 else 110}
            records.extend([pair, candidate])
        aggregate = fit_results.paired_aggregate(records)
        self.assertEqual(aggregate["wins"], 1)
        self.assertEqual(aggregate["samples"], 6)
        self.assertFalse(aggregate["aggregate_improvement_gate"])

    def test_fixed_p_fit_requires_three_points(self):
        insufficient = fit_results.fixed_p_fit([(10, 100), (20, 400)])
        self.assertIsNone(insufficient.get("exponent"))
        sufficient = fit_results.fixed_p_fit([(10, 100), (20, 400), (30, 900)])
        self.assertAlmostEqual(sufficient["exponent"], 2.0)
        self.assertEqual(len(sufficient["exponent_ci95"]), 2)


if __name__ == "__main__":
    unittest.main()
