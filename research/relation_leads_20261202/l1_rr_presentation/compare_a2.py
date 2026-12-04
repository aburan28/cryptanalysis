#!/usr/bin/env python3
"""Amendment A2: compare each lead's phase-1 run at --jobs 2 (2026-12-02) with
its rerun at --jobs 1, row by row.  Descriptive; the verdicts are the runner's
own (verdict.json), copied.  Rows are read only through custody.py
(owner review of cryptanalysis #2254, 2026-12-03).

Selection: the --jobs 2 run is the pinned 2026-12-02 sweep; the --jobs 1 run
must be the single phase-1 --jobs 1 run with a verdict.  A lead without one is
reported "pending"; nothing falls back.

For each lead (rr, rrsub):
- configuration: every cell command, with machine paths removed, must be
  identical in the two runs;
- input digests: a key present in both runs must have the same public input;
- replay (PROTOCOL.md A2: the raw arm must replay max_cols, n_vars and
  solving_degree_max exactly): on rows completed in both runs, max_cols, n_vars,
  solving_degree_max, x_r and planted_ok must be identical in both arms; any
  mismatch is reported and the script exits 3;
- recovered rows (completed only at --jobs 1) and lost rows (completed only at
  --jobs 2), each with its class in the other run: timed_out, censored (cell
  killed), not_attempted (pilot stop rule), failed;
- cell terminal status, wall and peak RSS in both runs.

Interference audit (PROTOCOL.md A2 disclosure): when the rr rerun's pkm-m2 raw
arm ran on a host that was busy at times, it is compared row by row with the
rrsub rerun's pkm-m2 raw arm (same command and seeds).  The first rr rerun
(20261203T055820Z) died with the container and has no verdict; a restarted rr
rerun runs on an idle host, and the audit is then a plain replay check.

Writes a2_comparison.json and a2_comparison.md next to this script.
Usage: python3 compare_a2.py
"""
import json
import sys
from pathlib import Path

import custody as C
from analyze import HISTORICAL_PHASE1, LEADS, select_runs

HERE = Path(__file__).resolve().parent
EXIT_CUSTODY = 3


def cell_config(run):
    return {cell["id"]: {a["arm"]: C.normalized_cmd(a["cmd"]) for a in cell.get("arms", [])}
            for cell in run.manifest["cells"]}


def compare(a, b, what):
    """a = --jobs 2 arm data, b = --jobs 1 arm data (custody.load_arm)."""
    for k in sorted(set(a["rows"]) & set(b["rows"])):
        if a["digest"][k] != b["digest"][k]:
            raise C.CustodyError(f"{what}: input digest differs at {k}")
    keys = C.join(a, b, what)
    mism = []
    for k in keys:
        for f in C.REPLAY_FIELDS:
            if a["rows"][k].get(f) != b["rows"][k].get(f):
                mism.append({"key": list(k), "field": f, "jobs2": a["rows"][k].get(f), "jobs1": b["rows"][k].get(f)})
    ca, cb = set(C.completed(a)), set(C.completed(b))
    cls = lambda d, k: d["class"].get(k, "absent")
    wall = lambda d, k: d["rows"][k].get("wall_s") if k in d["rows"] else None
    recovered = [{"key": list(k), "jobs2": cls(a, k), "jobs2_wall_s": wall(a, k), "jobs1_wall_s": wall(b, k),
                  "jobs1_max_cols": b["rows"][k]["max_cols"]} for k in sorted(cb - ca)]
    lost = [{"key": list(k), "jobs1": cls(b, k), "jobs1_wall_s": wall(b, k), "jobs2_wall_s": wall(a, k),
             "jobs2_max_cols": a["rows"][k]["max_cols"]} for k in sorted(ca - cb)]
    return {"completed_both": len(keys), "mismatches": mism, "recovered_at_jobs1": recovered, "lost_at_jobs1": lost}


def main():
    out = {"schema": "rel-leads-l1-a2-comparison/v2", "leads": {}}
    new_runs, arms1, failed = {}, {}, False
    try:
        sel1 = select_runs(HERE, 1, 1, {})
        for name in ("rr", "rrsub"):
            if sel1[name]["dir"] is None:
                out["leads"][name] = {"pending": sel1[name]["role"]}
                continue
            old = C.open_run(HERE / "runs" / LEADS[name] / HISTORICAL_PHASE1[name], HERE)
            new = C.open_run(sel1[name]["dir"], HERE)
            if new.jobs != 1 or old.jobs != 2 or new.verdict is None:
                raise C.CustodyError(f"{name}: jobs {old.jobs} -> {new.jobs}, verdict {new.verdict is not None}")
            if cell_config(old) != cell_config(new):
                raise C.CustodyError(f"{name}: cell commands differ between the two runs")
            a_old = {arm: C.load_arm(old, arm) for arm in ("baseline", "lead")}
            a_new = {arm: C.load_arm(new, arm) for arm in ("baseline", "lead")}
            new_runs[name], arms1[name] = new, a_new
            cmp_ = {arm: compare(a_old[arm], a_new[arm], f"{name} {arm}") for arm in ("baseline", "lead")}
            failed |= any(c["mismatches"] for c in cmp_.values())
            out["leads"][name] = {
                "run_jobs2": old.identity(), "run_jobs1": new.identity(),
                "verdict_jobs2": {k: old.verdict.get(k) for k in ("verdict", "reasons", "carried_m")},
                "verdict_jobs1": {k: new.verdict.get(k) for k in ("verdict", "reasons", "carried_m")},
                "arms": cmp_,
                "cells_jobs2": {arm: a_old[arm]["cells"] for arm in a_old},
                "cells_jobs1": {arm: a_new[arm]["cells"] for arm in a_new}}
        if "rr" in new_runs and "rrsub" in new_runs:
            sub = lambda d: {"rows": {k: v for k, v in d["rows"].items() if k[0] == 2},
                             "digest": d["digest"], "class": d["class"]}
            a, b = sub(arms1["rr"]["baseline"]), sub(arms1["rrsub"]["baseline"])
            c = compare(a, b, "interference audit m2 raw")
            failed |= bool(c["mismatches"])
            out["interference_audit_m2_baseline"] = {
                "a": f"rr rerun {new_runs['rr'].path.name} pkm-m2 raw arm",
                "b": f"rrsub rerun {new_runs['rrsub'].path.name} pkm-m2 raw arm, same command and seeds",
                "rows_a": len(a["rows"]), "rows_b": len(b["rows"]), "completed_both": c["completed_both"],
                "field_mismatches": c["mismatches"],
                "completed_in_b_only": c["recovered_at_jobs1"], "completed_in_a_only": c["lost_at_jobs1"],
                "class_differs": [list(k) for k in sorted(set(a["rows"]) | set(b["rows"]))
                                  if a["class"].get(k) != b["class"].get(k)]}
    except C.CustodyError as e:
        out = {"schema": "rel-leads-l1-a2-comparison/v2", "status": f"FAILED custody: {e}"}
        (HERE / "a2_comparison.FAILED.json").write_text(json.dumps(out, indent=1) + "\n")
        print(out["status"], file=sys.stderr)
        return EXIT_CUSTODY
    out["status"] = "FAILED: replay mismatch" if failed else "ok"
    (HERE / "a2_comparison.json").write_text(json.dumps(out, indent=1) + "\n")
    lines = ["# Amendment A2: phase 1 at --jobs 2 (2026-12-02) against --jobs 1", "",
             "`[pcc:unverified]`; descriptive; verdicts are the runner's own. Rows authenticated by `custody.py`.", "",
             f"Status: **{out['status']}**", ""]
    for name, d in out["leads"].items():
        if "pending" in d:
            lines += [f"## {name}: pending ({d['pending']})", ""]
            continue
        lines += [f"## {name}", "",
                  f"- runs: {d['run_jobs2']['run']} (--jobs 2) and {d['run_jobs1']['run']} (--jobs 1)",
                  f"- verdict at --jobs 2: **{d['verdict_jobs2']['verdict']}**: " + "; ".join(d["verdict_jobs2"]["reasons"]),
                  f"- verdict at --jobs 1: **{d['verdict_jobs1']['verdict']}**: " + "; ".join(d["verdict_jobs1"]["reasons"]), ""]
        for arm, c in d["arms"].items():
            lines.append(f"- {arm}: {c['completed_both']} rows completed in both runs, "
                         f"{len(c['mismatches'])} field mismatches; {len(c['recovered_at_jobs1'])} completed only "
                         f"at --jobs 1; {len(c['lost_at_jobs1'])} completed only at --jobs 2")
            for r in c["recovered_at_jobs1"]:
                lines.append(f"  - recovered {tuple(r['key'])}: --jobs 2 {r['jobs2']} ({r['jobs2_wall_s']}), "
                             f"--jobs 1 {r['jobs1_wall_s']:.1f} s, {r['jobs1_max_cols']} cols")
            for r in c["lost_at_jobs1"]:
                lines.append(f"  - lost {tuple(r['key'])}: --jobs 1 {r['jobs1']} ({r['jobs1_wall_s']}), "
                             f"--jobs 2 {r['jobs2_wall_s']:.1f} s")
        lines += ["", "| cell/arm | --jobs 2: status, wall s, peak GiB / ceiling | --jobs 1: status, wall s, peak GiB / ceiling |",
                  "|---|---|---|"]
        for arm in ("baseline", "lead"):
            c2, c1 = d["cells_jobs2"][arm], d["cells_jobs1"][arm]
            for cid in sorted(set(c2) | set(c1)):
                f = lambda s: (f"{s['status']}, {s['wall_seconds']:.0f}, {s['peak_rss_gib']:.2f} / "
                               f"{s['memory_ceiling_gib']}" if s and s.get("wall_seconds") is not None
                               else (s or {}).get("status", "–"))
                lines.append(f"| {cid}/{arm} | {f(c2.get(cid))} | {f(c1.get(cid))} |")
        lines.append("")
    ia = out.get("interference_audit_m2_baseline")
    if ia:
        lines += ["## m = 2 raw arm: rr rerun against rrsub rerun", "",
                  f"- {ia['rows_a']} / {ia['rows_b']} rows; {ia['completed_both']} completed in both; "
                  f"{len(ia['field_mismatches'])} field mismatches; completed only in the rr rerun: "
                  f"{len(ia['completed_in_a_only'])}; only in the rrsub rerun: {len(ia['completed_in_b_only'])}; "
                  f"rows whose class differs: {len(ia['class_differs'])}", ""]
    (HERE / "a2_comparison.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return EXIT_CUSTODY if failed else 0


if __name__ == "__main__":
    sys.exit(main())
