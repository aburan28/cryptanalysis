#!/usr/bin/env python3
"""Amendment A2: compare each lead's phase-1 run at --jobs 2 (2026-12-02) with
its rerun at --jobs 1 (2026-12-03), row by row.  Descriptive; the verdicts are
the runner's own (verdict.json), copied.

For each lead (rr, rrsub) and each arm (baseline = raw, lead):
- determinism: on rows completed in both runs, max_cols, n_vars,
  solving_degree_max, x_r and planted_ok must be identical;
- recovered rows: completed at --jobs 1, not at --jobs 2 (timed out, or
  never reached because the cell was killed), with both walls;
- lost rows: completed at --jobs 2, not at --jobs 1;
- cell status, wall and peak RSS in both runs.

Interference audit (PROTOCOL.md A2 disclosure, session log 2026-12-03): the
rr rerun's pkm-m2 baseline arm ran while other CPU work ran on the host
(about 05:59:40-06:01:55Z and 06:06:40-06:07:00Z).  The rrsub rerun's pkm-m2
baseline arm is the same command on the same seeds, run on an idle host;
the two are compared row by row (status and fields).

Writes a2_comparison.json and a2_comparison.md next to this script.
Usage: python3 compare_a2.py
"""
import glob
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
LEADS = {"rr": "LEAD-pkm-rr-presentation-20261202", "rrsub": "LEAD-pkm-rrsub-presentation-20261202"}
FIELDS = ("max_cols", "n_vars", "solving_degree_max", "x_r", "planted_ok")


def runs_by_jobs(lead):
    out = {}
    for r in sorted(glob.glob(str(HERE / "runs" / lead / "*-phase1"))):
        r = Path(r)
        if not (r / "verdict.json").exists():
            continue
        jobs = int(json.load(open(r / "manifest.json")).get("jobs") or 1)
        out[jobs] = r  # latest per jobs setting
    return out


def arm_rows(run, arm):
    """All tower rows of one arm, completed or timed out, keyed (m, kind, t, target, index)."""
    rows = {}
    for cell in sorted((run / "cells").glob("pkm-m*")):
        f = cell / f"{arm}.jsonl"
        if not f.exists():
            continue
        for line in open(f):
            line = line.strip()
            if not line:
                continue
            r = json.loads(line)
            if "summary" in r or r.get("control") != "tower":
                continue
            rows[(r["m"], r["kind"], r["t"], r["target"], r["target_index"])] = r
    return rows


def cell_status(run):
    out = {}
    for cell in sorted((run / "cells").glob("pkm-m*")):
        for arm in ("baseline", "lead"):
            f = cell / f"{arm}.status.json"
            if f.exists():
                s = json.load(open(f))
                out[f"{cell.name}/{arm}"] = {k: s.get(k) for k in ("status", "wall_seconds", "peak_rss_gib",
                                                                    "killed_by", "memory_ceiling_gib")}
    return out


def compare(a, b):
    """a = --jobs 2 rows, b = --jobs 1 rows of one arm."""
    done = lambda r: r is not None and not r.get("timed_out")
    mism, recovered, lost, both = [], [], [], 0
    for k in sorted(set(a) | set(b)):
        ra, rb = a.get(k), b.get(k)
        if done(ra) and done(rb):
            both += 1
            for f in FIELDS:
                if ra.get(f) != rb.get(f):
                    mism.append({"key": list(k), "field": f, "jobs2": ra.get(f), "jobs1": rb.get(f)})
        elif done(rb):
            recovered.append({"key": list(k), "jobs2": "timed_out" if ra else "not reached",
                              "jobs2_wall_s": ra.get("wall_s") if ra else None,
                              "jobs1_wall_s": rb.get("wall_s"), "jobs1_max_cols": rb.get("max_cols")})
        elif done(ra):
            lost.append({"key": list(k), "jobs1": "timed_out" if rb else "not reached",
                         "jobs1_wall_s": rb.get("wall_s") if rb else None,
                         "jobs2_wall_s": ra.get("wall_s"), "jobs2_max_cols": ra.get("max_cols")})
    return {"completed_both": both, "mismatches": mism, "recovered_at_jobs1": recovered, "lost_at_jobs1": lost}


def verdict(run):
    v = json.load(open(run / "verdict.json"))
    return {"verdict": v["verdict"], "reasons": v["reasons"], "carried_m": v.get("carried_m"), "run": str(run.relative_to(HERE))}


def main():
    out = {"schema": "rel-leads-l1-a2-comparison/v1", "leads": {}}
    new_runs = {}
    for name, lead in LEADS.items():
        rj = runs_by_jobs(lead)
        if 2 not in rj or 1 not in rj:
            out["leads"][name] = {"missing": sorted(rj)}
            continue
        old, new = rj[2], rj[1]
        new_runs[name] = new
        out["leads"][name] = {
            "verdict_jobs2": verdict(old), "verdict_jobs1": verdict(new),
            "arms": {arm: compare(arm_rows(old, arm), arm_rows(new, arm)) for arm in ("baseline", "lead")},
            "cells_jobs2": cell_status(old), "cells_jobs1": cell_status(new),
        }
    if "rr" in new_runs and "rrsub" in new_runs:
        a = {k: v for k, v in arm_rows(new_runs["rr"], "baseline").items() if k[0] == 2}
        b = {k: v for k, v in arm_rows(new_runs["rrsub"], "baseline").items() if k[0] == 2}
        c = compare(a, b)  # "jobs2" = rr rerun (host busy at times), "jobs1" = rrsub rerun (idle)
        status_diff = [list(k) for k in sorted(set(a) | set(b))
                       if (a.get(k) or {}).get("timed_out") != (b.get(k) or {}).get("timed_out")]
        out["interference_audit_m2_baseline"] = {
            "a": "rr rerun pkm-m2 baseline (other CPU work on the host at times)",
            "b": "rrsub rerun pkm-m2 baseline (idle host), same command and seeds",
            "rows_a": len(a), "rows_b": len(b), "completed_both": c["completed_both"],
            "field_mismatches": c["mismatches"],
            "completed_in_b_only": c["recovered_at_jobs1"], "completed_in_a_only": c["lost_at_jobs1"],
            "timed_out_status_differs": status_diff,
        }
    (HERE / "a2_comparison.json").write_text(json.dumps(out, indent=1) + "\n")
    lines = ["# Amendment A2: phase 1 at --jobs 2 (2026-12-02) against --jobs 1 (2026-12-03)", ""]
    for name, d in out["leads"].items():
        if "missing" in d:
            lines += [f"## {name}: runs missing (have jobs {d['missing']})", ""]
            continue
        lines += [f"## {name}", "",
                  f"- verdict at --jobs 2: **{d['verdict_jobs2']['verdict']}**: " + "; ".join(d["verdict_jobs2"]["reasons"]),
                  f"- verdict at --jobs 1: **{d['verdict_jobs1']['verdict']}**: " + "; ".join(d["verdict_jobs1"]["reasons"]), ""]
        for arm, c in d["arms"].items():
            lines.append(f"- {arm}: {c['completed_both']} rows completed in both runs, "
                         f"{len(c['mismatches'])} field mismatches; {len(c['recovered_at_jobs1'])} completed only "
                         f"at --jobs 1; {len(c['lost_at_jobs1'])} completed only at --jobs 2")
            for r in c["recovered_at_jobs1"]:
                lines.append(f"  - recovered {tuple(r['key'])}: --jobs 2 {r['jobs2']} "
                             f"({r['jobs2_wall_s']}), --jobs 1 {r['jobs1_wall_s']:.1f} s, {r['jobs1_max_cols']} cols")
            for r in c["lost_at_jobs1"]:
                lines.append(f"  - lost {tuple(r['key'])}: --jobs 1 {r['jobs1']} ({r['jobs1_wall_s']}), "
                             f"--jobs 2 {r['jobs2_wall_s']:.1f} s")
        lines += ["", "| cell/arm | --jobs 2 status, wall s, peak GiB / ceiling | --jobs 1 status, wall s, peak GiB / ceiling |",
                  "|---|---|---|"]
        for k in sorted(set(d["cells_jobs2"]) | set(d["cells_jobs1"])):
            f = lambda s: (f"{s['status']}, {s['wall_seconds']:.0f}, {s['peak_rss_gib']:.2f} / {s['memory_ceiling_gib']}"
                           if s else "–")
            lines.append(f"| {k} | {f(d['cells_jobs2'].get(k))} | {f(d['cells_jobs1'].get(k))} |")
        lines.append("")
    ia = out.get("interference_audit_m2_baseline")
    if ia:
        lines += ["## Interference audit: m = 2 raw arm, rr rerun against rrsub rerun", "",
                  f"- {ia['rows_a']} / {ia['rows_b']} rows; {ia['completed_both']} completed in both; "
                  f"{len(ia['field_mismatches'])} field mismatches; completed only in the rr rerun: "
                  f"{len(ia['completed_in_a_only'])}; only in the idle rrsub rerun: {len(ia['completed_in_b_only'])}; "
                  f"rows whose timed-out status differs: {len(ia['timed_out_status_differs'])}", ""]
    (HERE / "a2_comparison.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
