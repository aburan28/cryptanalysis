#!/usr/bin/env python3
"""Synthetic tests of custody.py and analyze.py (owner review of cryptanalysis #2254).

Each test builds small run trees in a temporary directory.  The reviewer's
counterexample: the rr --jobs 1 raw arm has no completed row at key k (it
timed out), the rrsub --jobs 1 raw arm has k at 100 columns and the rr lead
arm has k at 50.  The 2026-12-02 union pairing would report raw/rr = 2.0 at k
with no within-run pair; analyze.py must report no pair.

Usage: python3 test_custody.py   (exit 0 when every test passes)
"""
import copy
import hashlib
import json
import sys
import tempfile
from pathlib import Path

import analyze as A
import custody as C

P = 786433
KEY_K = (2, "kummer", 1, "planted", 0)


def row(target_index=0, target="planted", max_cols=50, timed_out=False, presentation="raw", **kw):
    r = {"control": "tower", "m": 2, "kind": "kummer", "t": 1, "target": target, "target_index": target_index,
         "p": P, "curve": {"a": 1, "b": 2}, "tower": {"g": 3, "zeta": 4}, "x_r": 5 + target_index,
         "timed_out": timed_out, "presentation": presentation, "wall_s": 0.1,
         "max_cols": max_cols, "n_vars": 3, "solving_degree_max": 3, "planted_ok": None if timed_out else True}
    r.update(kw)
    return r


def cmd(arm, pres):
    c = ["/x/pkm_tower_pilot", "--p", str(P), "--m", "2", "--kinds", "kummer", "--t-min", "1", "--max-t", "1",
         "--budget", "60", "--seed", "7", "--planted", "1", "--random", "0", "--ladder-t", "none",
         "--controls", "tower" if arm == "lead" else "tower,null,naive"]
    if arm == "lead":
        c += ["--tower-presentation", pres]
    return c + ["--out", f"/x/{arm}.jsonl"]


class Tree:
    def __init__(self, root):
        self.root = Path(root)
        self.pinned = copy.deepcopy(C.PINNED)
        for lead, (spec, _, pres) in C.PINNED["spec"].items():
            body = json.dumps({"id": lead, "presentation": pres}).encode()
            (self.root / spec).write_bytes(body)
            self.pinned["spec"][lead] = (spec, hashlib.sha256(body).hexdigest(), pres)

    def run(self, name, stamp, jobs, baseline_rows, lead_rows, verdict="FAIL", status="ok"):
        lead = A.LEADS[name]
        spec, sha, pres = self.pinned["spec"][lead]
        d = self.root / "runs" / lead / f"{stamp}-phase1"
        cell = d / "cells" / "pkm-m2"
        cell.mkdir(parents=True)
        man = {"schema": "lead-testing.run/v1", "lead_id": lead, "phase": 1, "jobs": jobs, "started": stamp,
               "lead_sha256": sha, "registry_sha256": self.pinned["registry_sha256"],
               "cryptanalysis": {"commit": "c0ffee", "dirty": False},
               "binaries": {"pilot": {"sha256": self.pinned["pilot_sha256"]}}, "memory_ceiling_gib": 12,
               "cells": [{"id": "pkm-m2", "m": 2, "arms": [{"arm": "baseline", "cmd": cmd("baseline", pres)},
                                                            {"arm": "lead", "cmd": cmd("lead", pres)}]}]}
        (d / "manifest.json").write_text(json.dumps(man))
        for arm, rows in (("baseline", baseline_rows), ("lead", lead_rows)):
            lines = [json.dumps(r) for r in rows]
            if status == "ok":
                lines.append(json.dumps({"summary": {"p": P, "rows": len(rows)}}))
            (cell / f"{arm}.jsonl").write_text("\n".join(lines) + "\n")
            (cell / f"{arm}.log").write_text("")
            (cell / f"{arm}.status.json").write_text(json.dumps({"status": status, "wall_seconds": 1.0,
                                                                  "peak_rss_gib": 0.1, "memory_ceiling_gib": 12}))
        if verdict:
            (d / "verdict.json").write_text(json.dumps({"verdict": verdict, "reasons": ["synthetic"]}))
        return d

    def analyze(self, jobs, override=None):
        return A.analyze(self.root, 1, jobs, override, spec_dir=self.root, pinned=self.pinned)


def expect_custody(fn, needle):
    try:
        fn()
    except C.CustodyError as e:
        assert needle in str(e), f"expected '{needle}' in: {e}"
        return
    raise AssertionError(f"no CustodyError (expected '{needle}')")


def base_tree(tmp):
    """rr and rrsub at --jobs 1, the reviewer's counterexample at key k; sym's 2026-12-02 run."""
    t = Tree(tmp)
    t.run("rr", "20261203T000000Z", 1, [row(timed_out=True, max_cols=None)], [row(max_cols=50, presentation="rr")])
    t.run("rrsub", "20261203T010000Z", 1, [row(max_cols=100)], [row(max_cols=80, presentation="rrsub")])
    t.run("sym", A.HISTORICAL_PHASE1["sym"][:16], 2, [row(max_cols=100)], [row(max_cols=60, presentation="sym")],
          verdict="PASS")
    return t


def test_counterexample_within_run():
    with tempfile.TemporaryDirectory() as tmp:
        t = base_tree(tmp)
        out, ok = t.analyze(1)
        assert ok, out["status"]
        rr_all = [r for r in out["within_run"]["rr"]["table"] if r["m"] == 2 and r["kind"] == "all"][0]
        assert rr_all["raw_over_rr"] == {"pairs": 0}, rr_all          # no within-run pair at k
        rrsub_all = [r for r in out["within_run"]["rrsub"]["table"] if r["m"] == 2 and r["kind"] == "all"][0]
        assert rrsub_all["raw_over_rrsub"]["pairs"] == 1 and abs(rrsub_all["raw_over_rrsub"]["geomean"] - 1.25) < 1e-12
        # the 2026-12-02 union pairing on the same data gives 2.0 at k, from rrsub's raw row
        runs = {n: C.open_run(Path(tmp) / "runs" / A.LEADS[n] / d, tmp, t.pinned) for n, d in
                (("rr", "20261203T000000Z-phase1"), ("rrsub", "20261203T010000Z-phase1"),
                 ("sym", A.HISTORICAL_PHASE1["sym"]))}
        arms = {n: {a: C.load_arm(r, a) for a in ("baseline", "lead")} for n, r in runs.items()}
        d7 = [e for e in A.d7(runs, arms, None) if e["lead"] == "rr"][0]
        assert d7["union_pairs"] == 1 and abs(d7["union_geomean"] - 2.0) < 1e-12
        assert d7["pairs_with_raw_row_from_another_run"] == 1 and d7["foreign_raw_origin"] == ["rrsub"]
        # sym appears only as the labelled historical reference; no cross-jobs diagnostic
        assert out["runs"]["sym"]["role"].startswith("historical reference")
        assert all("skipped" in d for d in out["cross_run_diagnostics"] if "sym" in (d["a"], d["b"]))


def test_missing_rerun_is_pending():
    with tempfile.TemporaryDirectory() as tmp:
        t = Tree(tmp)
        t.run("rr", "20261202T000000Z", 2, [row(max_cols=100)], [row(max_cols=50, presentation="rr")])
        t.run("rrsub", "20261203T010000Z", 1, [row(max_cols=100)], [row(max_cols=80, presentation="rrsub")])
        t.run("sym", A.HISTORICAL_PHASE1["sym"][:16], 2, [row(max_cols=100)], [row(max_cols=60, presentation="sym")])
        out, ok = t.analyze(1)
        assert out["runs"]["rr"]["run"] is None and out["runs"]["rr"]["role"].startswith("pending")
        assert "rr" not in out["within_run"]


def test_run_without_verdict_is_not_selected():
    with tempfile.TemporaryDirectory() as tmp:
        t = base_tree(tmp)
        t.run("rr", "20261203T120000Z", 1, [row(max_cols=100)], [row(max_cols=50, presentation="rr")], verdict=None)
        out, ok = t.analyze(1)
        assert out["runs"]["rr"]["run"] == "20261203T000000Z-phase1"


def test_two_candidate_reruns_need_explicit_choice():
    with tempfile.TemporaryDirectory() as tmp:
        t = base_tree(tmp)
        t.run("rr", "20261203T120000Z", 1, [row(max_cols=100)], [row(max_cols=50, presentation="rr")])
        expect_custody(lambda: t.analyze(1), "choose one with --run")


def test_duplicate_row_rejected():
    with tempfile.TemporaryDirectory() as tmp:
        t = base_tree(tmp)
        d = t.run("rr", "20261203T120000Z", 1, [row(max_cols=100), row(max_cols=90)],
                  [row(max_cols=50, presentation="rr")])
        expect_custody(lambda: C.load_arm(C.open_run(d, tmp, t.pinned), "baseline"), "duplicate row")


def test_missing_field_rejected():
    with tempfile.TemporaryDirectory() as tmp:
        t = base_tree(tmp)
        r = row(max_cols=100)
        del r["x_r"]
        d = t.run("rr", "20261203T120000Z", 1, [r], [row(max_cols=50, presentation="rr")])
        expect_custody(lambda: C.load_arm(C.open_run(d, tmp, t.pinned), "baseline"), "missing ['x_r']")


def test_completed_row_without_metric_rejected():
    with tempfile.TemporaryDirectory() as tmp:
        t = base_tree(tmp)
        d = t.run("rr", "20261203T120000Z", 1, [row(max_cols=None)], [row(max_cols=50, presentation="rr")])
        expect_custody(lambda: C.load_arm(C.open_run(d, tmp, t.pinned), "baseline"), "completed row without")


def test_wrong_field_rejected():
    with tempfile.TemporaryDirectory() as tmp:
        t = base_tree(tmp)
        d = t.run("rr", "20261203T120000Z", 1, [row(max_cols=100, p=65537)], [row(max_cols=50, presentation="rr")])
        expect_custody(lambda: C.load_arm(C.open_run(d, tmp, t.pinned), "baseline"), "p 65537")


def test_input_digest_mismatch_rejected():
    with tempfile.TemporaryDirectory() as tmp:
        t = base_tree(tmp)
        d = t.run("rr", "20261203T120000Z", 1, [row(max_cols=100)],
                  [row(max_cols=50, presentation="rr", curve={"a": 9, "b": 9})])
        r = C.open_run(d, tmp, t.pinned)
        expect_custody(lambda: C.join(C.load_arm(r, "baseline"), C.load_arm(r, "lead"), "join"), "input digest")


def test_replay_mismatch_fails_closed():
    with tempfile.TemporaryDirectory() as tmp:
        t = Tree(tmp)
        t.run("rr", "20261203T000000Z", 1, [row(max_cols=100)], [row(max_cols=50, presentation="rr")])
        t.run("rrsub", "20261203T010000Z", 1, [row(max_cols=101)], [row(max_cols=80, presentation="rrsub")])
        t.run("sym", A.HISTORICAL_PHASE1["sym"][:16], 2, [row(max_cols=100)], [row(max_cols=60, presentation="sym")])
        out, ok = t.analyze(1)
        assert not ok and out["status"].startswith("FAILED") and "within_run" not in out


def test_spec_hash_mismatch_rejected():
    with tempfile.TemporaryDirectory() as tmp:
        t = base_tree(tmp)
        (Path(tmp) / "lead-rr-presentation.json").write_text("{}")
        expect_custody(lambda: t.analyze(1), "spec sha256")


def test_missing_planned_row_in_ok_cell_rejected():
    with tempfile.TemporaryDirectory() as tmp:
        t = base_tree(tmp)
        d = t.run("rr", "20261203T120000Z", 1, [], [row(max_cols=50, presentation="rr")])
        expect_custody(lambda: C.load_arm(C.open_run(d, tmp, t.pinned), "baseline"), "missing, cell ok")


def test_killed_cell_rows_are_censored():
    with tempfile.TemporaryDirectory() as tmp:
        t = base_tree(tmp)
        d = t.run("rr", "20261203T120000Z", 1, [], [], status="oom_killed")
        a = C.load_arm(C.open_run(d, tmp, t.pinned), "baseline")
        assert a["class"][KEY_K] == "censored" and a["cells"]["pkm-m2"]["censored"] == 1


def test_status_without_summary_rejected():
    with tempfile.TemporaryDirectory() as tmp:
        t = base_tree(tmp)
        d = t.run("rr", "20261203T120000Z", 1, [row(max_cols=100)], [row(max_cols=50, presentation="rr")])
        f = d / "cells" / "pkm-m2" / "baseline.jsonl"
        f.write_text("\n".join(l for l in f.read_text().splitlines() if "summary" not in l) + "\n")
        expect_custody(lambda: C.load_arm(C.open_run(d, tmp, t.pinned), "baseline"), "summary line absent")


def main():
    tests = [v for k, v in sorted(globals().items()) if k.startswith("test_")]
    bad = 0
    for t in tests:
        try:
            t()
            print(f"ok   {t.__name__}")
        except Exception as e:  # noqa: BLE001
            bad += 1
            print(f"FAIL {t.__name__}: {type(e).__name__}: {e}")
    print(f"{len(tests) - bad}/{len(tests)} passed")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
