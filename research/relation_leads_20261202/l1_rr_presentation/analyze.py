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
Run selection (amendment A2, 2026-12-03): each lead may have phase-N runs at
--jobs 2 (the 2026-12-02 sweeps) and --jobs 1 (the A2 reruns).  --jobs 2, the
default, selects the latest --jobs 2 run of each lead and reproduces the
committed 2026-12-02 outputs unchanged.  --jobs 1 selects the latest --jobs 1
run of each lead, falls back to its --jobs 2 run where no --jobs 1 run exists
(sym, which A2 does not rerun), records each run's jobs in the summary, and
writes every output with the suffix "_jobs1".
Usage: python3 analyze.py [--phase 1] [--jobs 2|1]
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


def run_jobs(run):
    m = json.load(open(run / "manifest.json"))
    return int(m.get("jobs") or 1)


def latest_run(lead, phase, jobs=2, fallback=False):
    runs = [Path(r) for r in sorted(glob.glob(str(HERE / "runs" / lead / f"*-phase{phase}")))
            if (Path(r) / "verdict.json").exists()]
    pick = [r for r in runs if run_jobs(r) == jobs]
    if not pick and fallback:
        pick = runs
    return pick[-1] if pick else None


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
    ap.add_argument("--jobs", type=int, default=2, choices=[1, 2])
    args = ap.parse_args()
    tag = "" if args.jobs == 2 else f"_jobs{args.jobs}"
    runs = {k: latest_run(v, args.phase, args.jobs, fallback=args.jobs == 1) for k, v in LEADS.items()}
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
    if tag:
        summary["jobs_per_run"] = {k: run_jobs(v) if v else None for k, v in runs.items()}
        summary["note"] = ("A2 rerun analysis: rr and rrsub at --jobs 1; a run listed with jobs 2 is the 2026-12-02 "
                           "run (no reach comparison across jobs settings, PROTOCOL.md amendment A2)")
    (HERE / f"summary_phase{args.phase}{tag}.json").write_text(json.dumps(summary, indent=1) + "\n")
    print(json.dumps(summary["verdicts"], indent=1))
    print("raw replay:", replay["compared"], "common rows,", len(replay["mismatches"]), "mismatches")

    def f(d):
        if not d or not d.get("pairs"):
            return "–"
        ci = d.get("ci95")
        return f"{d['geomean']:.2f}" + (f" [{ci[0]:.2f}, {ci[1]:.2f}]" if ci else "") + f" (n={d['pairs']})"
    lines = ["| m | kind | raw/rr | raw/rrsub | raw/sym | sym/rr | sym/rrsub | rr/rrsub | max N raw / rr / rrsub / sym |",
             "|--:|---|---|---|---|---|---|---|---|"]
    for r in table:
        lines.append(f"| {r['m']} | {r['kind']} | {f(r.get('raw_over_rr'))} | {f(r.get('raw_over_rrsub'))} | "
                     f"{f(r.get('raw_over_sym'))} | {f(r.get('sym_over_rr'))} | {f(r.get('sym_over_rrsub'))} | "
                     f"{f(r.get('rr_over_rrsub'))} | "
                     f"{r.get('max_N_raw')} / {r.get('max_N_rr')} / {r.get('max_N_rrsub')} / {r.get('max_N_sym')} |")
    (HERE / f"table_phase{args.phase}{tag}.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    try:
        plot(arms, ms, kinds, args.phase, summary, tag)
    except ImportError as e:
        print("no plot:", e)


STYLE = {"raw": ("#555555", "o"), "sym": ("#2a6f97", "s"), "rr": ("#c44536", "^"), "rrsub": ("#4d9078", "v")}


def save(fig, stem):
    out = HERE / "figures"
    out.mkdir(exist_ok=True)
    for ext in ("svg", "pdf"):
        fig.savefig(out / f"{stem}.{ext}", dpi=150)
    # PNG preview: 72 dpi, palette-quantised so it stays under the 64 KiB data-file limit (tools/artifacts)
    import io
    from PIL import Image
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=72)
    buf.seek(0)
    Image.open(buf).convert("RGB").quantize(colors=64).save(out / f"{stem}.png", optimize=True)


def plot(arms, ms, kinds, phase, summary, tag=""):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    figs = []
    # 1. the headline: paired raw/x max_cols ratio per m, all kinds pooled
    fig, ax = plt.subplots(figsize=(6.4, 4.0))
    for j, x in enumerate(("sym", "rr", "rrsub")):
        pts = [(r["m"], r[f"raw_over_{x}"]) for r in summary["table"]
               if r["kind"] == "all" and r.get(f"raw_over_{x}", {}).get("pairs")]
        if not pts:
            continue
        mm = [m + 0.08 * (j - 1) for m, _ in pts]
        g = [d["geomean"] for _, d in pts]
        lo = [d["geomean"] - (d["ci95"] or [d["geomean"]] * 2)[0] for _, d in pts]
        hi = [(d["ci95"] or [d["geomean"]] * 2)[1] - d["geomean"] for _, d in pts]
        ax.errorbar(mm, g, yerr=[lo, hi], marker=STYLE[x][1], ms=5, lw=1.2, capsize=3, color=STYLE[x][0],
                    label=f"raw / {x}")
    ax.axhline(1.0, color="black", lw=0.6)
    ax.set_yscale("log", base=2)
    ax.set_xticks(sorted({r["m"] for r in summary["table"]}))
    ax.set_xlabel("m (decomposition length)")
    ax.set_ylabel("paired max_cols ratio, raw / presentation\n(> 1: presentation narrower)")
    ax.set_title(f"L1 phase {phase}{' (A2 rerun: rr, rrsub at --jobs 1)' if tag else ''}: "
                 "F4 width of the PKM tower presentations (completed rows)", fontsize=9)
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    save(fig, f"l1_ratio_phase{phase}{tag}")
    figs.append(fig)
    # 2. per kind and m: geomean max_cols against N
    show = [m for m in ms if m <= 6]
    fig, axes = plt.subplots(len(kinds), len(show), figsize=(3.0 * len(show), 2.6 * len(kinds)), squeeze=False)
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
                ax.plot(xs, [math.exp(sum(pts[x]) / len(pts[x])) for x in xs], marker=STYLE[name][1], ms=3,
                        lw=1, color=STYLE[name][0], label=name)
            ax.set_yscale("log")
            ax.set_title(f"{kind}, m = {m}", fontsize=8)
            if i == len(kinds) - 1:
                ax.set_xlabel("N = m t", fontsize=8)
            if j == 0:
                ax.set_ylabel("widest F4 matrix (cols)", fontsize=8)
            ax.tick_params(labelsize=7)
    axes[0][0].legend(frameon=False, fontsize=7)
    fig.suptitle(f"L1: PKM tower presentations, lead-sweep phase {phase}{' (A2 rerun, --jobs 1)' if tag else ''}. Geomean over the completed rows of each arm\n"
                 "(unpaired: a point at large N covers only the targets that finished in that arm)", fontsize=9)
    fig.tight_layout()
    save(fig, f"l1_max_cols_phase{phase}{tag}")
    figs.append(fig)
    # 3. report PDF: verdicts and replay check, then the two figures
    fig = plt.figure(figsize=(8.27, 11.69))
    txt = [f"L1 (REL-LEADS-20261202): PKM tower presentations rr / rrsub, lead-sweep phase {phase}"
           + (" - amendment A2 rerun (--jobs 1)" if tag else ""),
           "[pcc:unverified]; toy parameters (p = 786433); no speed claim, no claim about rho.", "",
           "Gate verdicts (the runner's verdict.json, copied):"]
    for k, v in summary["verdicts"].items():
        txt.append(f"  {k}: " + ("not run" if not v else f"{v['verdict']}  " + "; ".join(v["reasons"])))
    rp = summary["replay_raw_arms"]
    txt += ["", f"Replay check across the raw baseline arms: {rp['compared']} common rows, "
            f"{len(rp['mismatches'])} mismatches.", "",
            "Paired max_cols ratios, all kinds pooled (geomean [95% bootstrap], pairs):"]
    for r in summary["table"]:
        if r["kind"] != "all":
            continue
        cells = []
        for x in ("raw_over_rr", "raw_over_rrsub", "raw_over_sym", "sym_over_rr", "sym_over_rrsub", "rr_over_rrsub"):
            d = r.get(x) or {}
            if d.get("pairs"):
                ci = d.get("ci95") or [float("nan")] * 2
                cells.append(f"{x.replace('_over_', '/'):>10} {d['geomean']:.2f} [{ci[0]:.2f}, {ci[1]:.2f}] n={d['pairs']}")
        txt.append(f"  m = {r['m']}:" + ("" if cells else " no completed common rows"))
        txt += ["    " + c for c in cells]
    if tag:
        txt += ["", "Runs and their --jobs: " + ", ".join(f"{k} {summary['runs'][k]} (jobs {j})"
                                                   for k, j in summary["jobs_per_run"].items()),
                "No reach comparison is made across jobs settings (amendment A2)."]
    txt += ["", "Source: research/relation_leads_20261202/l1_rr_presentation/summary_phase{0}{1}.json".format(phase, tag)]
    fig.text(0.06, 0.95, "\n".join(txt), va="top", ha="left", fontsize=7.5, family="monospace", wrap=True)
    with PdfPages(HERE / "figures" / f"l1_report_phase{phase}{tag}.pdf") as pdf:
        pdf.savefig(fig)
        for f_ in figs:
            pdf.savefig(f_)
    for f_ in figs + [fig]:
        plt.close(f_)


if __name__ == "__main__":
    main()
