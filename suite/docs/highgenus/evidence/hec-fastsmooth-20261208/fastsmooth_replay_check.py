#!/usr/bin/env python3
"""Replay (pass 2) check for study hec-fastsmooth-20261208: repeatability and A/A timing control.

POST-HOC and DESCRIPTIVE. PREREG.md freezes the replay pass ("every cell of measured seed 1 again ... repeatability and A/A timing control;
not an independent replicate") but names no statistic for it, and fastsmooth_summary.py (frozen) does not compute one. This script was
written after the measured stage had finished and its tables had been read; it defines the statistic below and no decision rule depends on it.

For every (nb, arm) of the replayed seed it reports
  * repeat_ok: the E0-stripped JSON of pass 1 and pass 2 are equal (the same removal list as the identity gate E0), and for the decomposition
    and walk arms also `relations.group_ops`, `field_ops.index_calculus.mul`, `field_ops.factor_base.{mul,inv}` and
    `linear_algebra.stats.mulmods` are equal (operation counts are deterministic);
  * wall_p2_over_p1, e2e_p2_over_p1 (end-to-end seconds) and total_p2_over_p1 (total must be 1 when the counts are deterministic).
and the spread of wall_p2_over_p1 and e2e_p2_over_p1 over the arms (the A/A noise floor of a time ratio on this host).

usage: python3 -I fastsmooth_replay_check.py MEASURED_DIR [--seed N] [--json out.json] [--md out.md]
"""
import argparse, importlib.util, json, os, statistics, sys

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("rcs", os.path.join(HERE, "fastsmooth_summary.py"))
rcs = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rcs)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dir")
    ap.add_argument("--seed", type=int, default=2194512143)
    ap.add_argument("--json")
    ap.add_argument("--md")
    a = ap.parse_args()
    runs = rcs.read_dir(a.dir)
    rows = []
    for (p, nb, seed, arm), r1 in sorted(runs.items()):
        if p != 1 or seed != a.seed:
            continue
        r2 = runs.get((2, nb, seed, arm))
        if r2 is None:
            rows.append({"nb": nb, "arm": arm, "status": "no replay"})
            continue
        if "raw" in r1 and "raw" in r2:
            diffs = rcs.diff_paths(r1["raw"], r2["raw"])
        else:   # the rho models carry no stripped copy: only their counts are compared below
            diffs = []
        row = {"nb": nb, "arm": arm, "status": "ok", "stripped_equal": not diffs, "differing_keys": list(diffs)[:6]}
        if r1.get("total") is not None and r2.get("total") is not None:
            same_counts = all(r1.get(k) == r2.get(k) for k in ("total", "relops", "fbmul", "fbinv", "relmul", "relinv", "relations", "recovered", "columns"))
            row["counts_equal"] = bool(same_counts)
            row["total_p2_over_p1"] = r2["total"] / r1["total"]
            row["wall_p2_over_p1"] = r2["wall"] / r1["wall"]
            row["e2e_p2_over_p1"] = r2["e2e"] / r1["e2e"]
            row["rel_s_p2_over_p1"] = r2["rel_s"] / r1["rel_s"]
        elif r1.get("model_total") is not None:
            row["counts_equal"] = bool(r1["model_ops"] == r2["model_ops"] and r1["model_total"] == r2["model_total"])
            row["model_wall_p2_over_p1"] = (r2["model_wall"] / r1["model_wall"]) if r1["model_wall"] else None
        row["repeat_ok"] = bool(row["stripped_equal"] and row.get("counts_equal", True))
        rows.append(row)
    walls = [r["wall_p2_over_p1"] for r in rows if r.get("wall_p2_over_p1")]
    e2es = [r["e2e_p2_over_p1"] for r in rows if r.get("e2e_p2_over_p1")]
    res = {"seed": a.seed, "rows": rows,
           "all_repeat_ok": all(r.get("repeat_ok") for r in rows if r["status"] == "ok") and all(r["status"] == "ok" for r in rows),
           "wall_p2_over_p1": {"n": len(walls), "min": min(walls), "median": statistics.median(walls), "max": max(walls)} if walls else None,
           "e2e_p2_over_p1": {"n": len(e2es), "min": min(e2es), "median": statistics.median(e2es), "max": max(e2es)} if e2es else None}
    if a.json:
        json.dump(res, open(a.json, "w"), indent=1, sort_keys=True)
    lines = [f"## replay (pass 2) of seed {a.seed}: repeatability and A/A timing (post-hoc, descriptive)",
             f"all cells repeat (stripped JSON and operation counts equal): {res['all_repeat_ok']}; cells: {len(rows)}",
             "", "| nb | arm | repeat_ok | counts_equal | total p2/p1 | end-to-end p2/p1 | wall p2/p1 | relation s p2/p1 | differing keys |", "|---:|:--|:--|:--|---:|---:|---:|---:|:--|"]
    f = lambda x: "" if x is None else f"{x:.3f}"
    for r in rows:
        lines.append(f"| {r['nb']} | {r['arm']} | {r.get('repeat_ok')} | {r.get('counts_equal')} | {f(r.get('total_p2_over_p1'))} | "
                     f"{f(r.get('e2e_p2_over_p1'))} | {f(r.get('wall_p2_over_p1'))} | {f(r.get('rel_s_p2_over_p1'))} | {', '.join(r.get('differing_keys', []))} |")
    if res["wall_p2_over_p1"]:
        w = res["wall_p2_over_p1"]
        lines.append(f"\nwall p2/p1 over {w['n']} arms: min {w['min']:.3f}, median {w['median']:.3f}, max {w['max']:.3f}")
    if res["e2e_p2_over_p1"]:
        w = res["e2e_p2_over_p1"]
        lines.append(f"end-to-end p2/p1 over {w['n']} arms: min {w['min']:.3f}, median {w['median']:.3f}, max {w['max']:.3f}")
    out = "\n".join(lines) + "\n"
    if a.md:
        open(a.md, "w").write(out)
    print(out)
    return 0 if res["all_repeat_ok"] else 1


sys.exit(main())
