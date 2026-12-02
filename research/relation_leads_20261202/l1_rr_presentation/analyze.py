#!/usr/bin/env python3
"""Analysis of L1 (rr / rrsub presentations of the PKM tower system).

Reads the phase-N lead-sweep run trees of the three specs under runs/:
  LEAD-pkm-rr-presentation-20261202, LEAD-pkm-rrsub-presentation-20261202,
  LEAD-pkm-sym-reference-20261202
and writes summary_phase<N>.json, per-kind tables, and figures/l1_max_cols_phase<N>.{svg,png,pdf}.

- The gate verdict is the runner's own (verdict.json), copied, never re-derived here.
- Descriptive pairings (not gates): every presentation against raw and against
  each other on identical (m, kind, t, target, index) cells, completed rows only,
  geometric mean of max_cols ratios with a 95% percentile bootstrap.
- Replay check: the three sweeps' raw baseline arms are the same deterministic
  program on the same seeds; their max_cols and solving degrees must agree on
  every common completed row.
Usage: python3 analyze.py [--phase 1]
"""
import argparse
import glob
import hashlib
import json
import math
import random
from pathlib import Path

HERE = Path(__file__).resolve().parent
LEADS = {"rr": "LEAD-pkm-rr-presentation-20261202",
         "rrsub": "LEAD-pkm-rrsub-presentation-20261202",
         "sym": "LEAD-pkm-sym-reference-20261202"}
MASTER = "0x52454c4c45414453"
STUDY = "REL-LEADS-20261202"


def rng_for(name):
    h = hashlib.sha256(f"{MASTER}|{STUDY}|1|all|analysis|{name}".encode()).digest()
    return random.Random(int.from_bytes(h[:8], "big"))


def latest_run(lead, phase):
    runs = sorted(glob.glob(str(HERE / "runs" / lead / f"*-phase{phase}")))
    return Path(runs[-1]) if runs else None


def rows_of(path):
    out = {}
    if not path.exists():
        return out
    for line in open(path):
        line = line.strip()
        if not line:
            continue
        r = json.loads(line)
        if "summary" in r or r.get("control") != "tower" or r.get("timed_out"):
            continue
        out[(r["m"], r["kind"], r["t"], r["target"], r["target_index"])] = r
    return out


def boot_ci(logs, rng, n=10000):
    if len(logs) < 2:
        return None
    k = len(logs)
    st = sorted(sum(logs[rng.randrange(k)] for _ in range(k)) / k for _ in range(n))
    return [math.exp(st[int(0.025 * n)]), math.exp(st[int(0.975 * n) - 1])]


def pair(a, b, rng, metric="max_cols"):
    """geomean of a[metric]/b[metric] (b narrower => > 1) over common keys."""
    keys = sorted(set(a) & set(b))
    logs = [math.log(a[k][metric] / b[k][metric]) for k in keys if a[k].get(metric) and b[k].get(metric)]
    if not logs:
        return {"pairs": 0}
    return {"pairs": len(logs), "geomean": math.exp(sum(logs) / len(logs)), "ci95": boot_ci(logs, rng)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--phase", type=int, default=1)
    args = ap.parse_args()
    runs = {k: latest_run(v, args.phase) for k, v in LEADS.items()}
    arms = {}
    raws = {}
    verdicts = {}
    for name, run in runs.items():
        if run is None:
            continue
        v = run / "verdict.json"
        verdicts[name] = json.load(open(v)) if v.exists() else None
        lead_rows, raw_rows = {}, {}
        for cell in sorted((run / "cells").glob("pkm-m*")):
            lead_rows.update(rows_of(cell / "lead.jsonl"))
            raw_rows.update(rows_of(cell / "baseline.jsonl"))
        arms[name] = lead_rows
        raws[name] = raw_rows
    # replay check across the raw baselines
    replay = {"compared": 0, "mismatches": []}
    names = list(raws)
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            a, b = raws[names[i]], raws[names[j]]
            for k in sorted(set(a) & set(b)):
                replay["compared"] += 1
                for f in ("max_cols", "solving_degree_max", "n_vars", "x_r", "planted_ok"):
                    if a[k].get(f) != b[k].get(f):
                        replay["mismatches"].append({"key": list(k), "field": f, names[i]: a[k].get(f),
                                                     names[j]: b[k].get(f)})
    raw = {}
    for n in names:
        for k, r in raws[n].items():
            raw.setdefault(k, r)
    arms["raw"] = raw
    rng = rng_for("l1-bootstrap")
    ms = sorted({k[0] for a in arms.values() for k in a})
    kinds = ["kummer", "dickson", "isogeny"]
    table = []
    for m in ms:
        for kind in kinds + ["all"]:
            sel = lambda d: {k: v for k, v in d.items() if k[0] == m and (kind == "all" or k[1] == kind)}
            row = {"m": m, "kind": kind}
            for x in ("rr", "rrsub", "sym"):
                if x in arms:
                    row[f"raw_over_{x}"] = pair(sel(arms["raw"]), sel(arms[x]), rng)
            if "rr" in arms and "sym" in arms:
                row["sym_over_rr"] = pair(sel(arms["sym"]), sel(arms["rr"]), rng)
            if "rrsub" in arms and "sym" in arms:
                row["sym_over_rrsub"] = pair(sel(arms["sym"]), sel(arms["rrsub"]), rng)
            if "rrsub" in arms and "rr" in arms:
                row["rr_over_rrsub"] = pair(sel(arms["rr"]), sel(arms["rrsub"]), rng)
            for x, d in arms.items():
                s = sel(d)
                row[f"max_N_{x}"] = max((k[2] * m for k in s), default=None)
                row[f"rows_{x}"] = len(s)
            table.append(row)
    summary = {"schema": "rel-leads-l1-summary/v1", "phase": args.phase,
               "runs": {k: str(v.relative_to(HERE)) if v else None for k, v in runs.items()},
               "verdicts": {k: ({"verdict": v["verdict"], "reasons": v["reasons"], "carried_m": v.get("carried_m")}
                                if v else None) for k, v in verdicts.items()},
               "replay_raw_arms": replay, "table": table}
    (HERE / f"summary_phase{args.phase}.json").write_text(json.dumps(summary, indent=1) + "\n")
    print(json.dumps(summary["verdicts"], indent=1))
    print("raw replay:", replay["compared"], "common rows,", len(replay["mismatches"]), "mismatches")

    def f(d):
        if not d or not d.get("pairs"):
            return "–"
        ci = d.get("ci95")
        return f"{d['geomean']:.2f}" + (f" [{ci[0]:.2f}, {ci[1]:.2f}]" if ci else "") + f" (n={d['pairs']})"
    lines = ["| m | kind | raw/rr | raw/rrsub | raw/sym | sym/rr | sym/rrsub | max N raw / rr / rrsub / sym |",
             "|--:|---|---|---|---|---|---|---|"]
    for r in table:
        lines.append(f"| {r['m']} | {r['kind']} | {f(r.get('raw_over_rr'))} | {f(r.get('raw_over_rrsub'))} | "
                     f"{f(r.get('raw_over_sym'))} | {f(r.get('sym_over_rr'))} | {f(r.get('sym_over_rrsub'))} | "
                     f"{r.get('max_N_raw')} / {r.get('max_N_rr')} / {r.get('max_N_rrsub')} / {r.get('max_N_sym')} |")
    (HERE / f"table_phase{args.phase}.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    try:
        plot(arms, ms, kinds, args.phase)
    except ImportError as e:
        print("no plot:", e)


def plot(arms, ms, kinds, phase):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    show = [m for m in ms if m <= 6]
    fig, axes = plt.subplots(len(kinds), len(show), figsize=(3.0 * len(show), 2.6 * len(kinds)), squeeze=False)
    style = {"raw": ("#555555", "o"), "sym": ("#2a6f97", "s"), "rr": ("#c44536", "^"), "rrsub": ("#4d9078", "v")}
    for i, kind in enumerate(kinds):
        for j, m in enumerate(show):
            ax = axes[i][j]
            for name in ("raw", "sym", "rr", "rrsub"):
                if name not in arms:
                    continue
                pts = {}
                for k, r in arms[name].items():
                    if k[0] == m and k[1] == kind and r.get("max_cols"):
                        pts.setdefault(k[2] * m, []).append(math.log(r["max_cols"]))
                if not pts:
                    continue
                xs = sorted(pts)
                ax.plot(xs, [math.exp(sum(pts[x]) / len(pts[x])) for x in xs], marker=style[name][1], ms=3,
                        lw=1, color=style[name][0], label=name)
            ax.set_yscale("log")
            ax.set_title(f"{kind}, m = {m}", fontsize=8)
            if i == len(kinds) - 1:
                ax.set_xlabel("N = m t", fontsize=8)
            if j == 0:
                ax.set_ylabel("widest F4 matrix (cols)", fontsize=8)
            ax.tick_params(labelsize=7)
    axes[0][0].legend(frameon=False, fontsize=7)
    fig.suptitle(f"L1: PKM tower presentations, lead-sweep phase {phase} (completed rows, geomean over targets)", fontsize=9)
    fig.tight_layout()
    out = HERE / "figures"
    out.mkdir(exist_ok=True)
    for ext in ("svg", "png", "pdf"):
        fig.savefig(out / f"l1_max_cols_phase{phase}.{ext}", dpi=(72 if ext == "png" else 150))


if __name__ == "__main__":
    main()
