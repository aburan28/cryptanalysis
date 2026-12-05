#!/usr/bin/env python3
"""Within-run analysis of L1 (rr / rrsub presentations of the PKM tower system).

Rewritten 2026-12-03 after the owner's review of cryptanalysis #2254.  The
2026-12-02 outputs (summary_phase1.json, table_phase1.md, figures/l1_*_phase1.*)
are historical; analyze_v1_20261202.py regenerates them exactly, defect D7
included.  This script reads rows only through custody.py and writes its own
outputs under analysis/.

Run selection, never silent:
- --jobs 2 (phase 1): the three 2026-12-02 sweeps, pinned by directory name.
- --jobs 1: rr and rrsub must each have exactly one phase-N run at --jobs 1
  with a verdict (amendment A2).  A lead without one is reported "pending";
  there is no fallback to its --jobs 2 run.  Only sym, which A2 does not
  rerun, appears, as a historical reference (its 2026-12-02 run), in a section
  of its own.
- --run NAME=DIR overrides the selection for one lead (recorded).

What is computed:
- per run, the gate verdict copied from verdict.json (never re-derived);
- per run, the planned-row accounting of both arms (completed, failed,
  timed out, not attempted under the pilot's stop rules, censored by a killed
  cell) and each cell's terminal status;
- per run, within-run pairs only: the lead arm against the raw (baseline) arm
  of the same run, on keys completed in both, with equal input digests;
  geometric mean of raw/lead max_cols and a 95% percentile bootstrap (one
  derived stream per comparison);
- per run, reach within the run: the largest N = m t completed by each arm;
  no reach is compared across runs or jobs settings;
- replay across every pair of selected raw arms (same program, same seeds):
  any field mismatch or input-digest mismatch stops the analysis (exit 3) and
  writes only a failure record;
- cross-run diagnostics, in a separate labelled section: lead arm against lead
  arm of another run at the same jobs setting (sym/rr, sym/rrsub, rr/rrsub at
  --jobs 2; rr/rrsub at --jobs 1), digest-checked;
- at phase 1, --jobs 2: D7, the historical union pairing recomputed and
  checked against summary_phase1.json, with the number of its pairs whose raw
  row came from another run.

Usage: python3 analyze.py [--phase 1] [--jobs 2|1] [--run rr=runs/.../DIR]
"""
import argparse
import hashlib
import json
import math
import random
import sys
from pathlib import Path

import custody as C

HERE = Path(__file__).resolve().parent
LEADS = {"rr": "LEAD-pkm-rr-presentation-20261202",
         "rrsub": "LEAD-pkm-rrsub-presentation-20261202",
         "sym": "LEAD-pkm-sym-reference-20261202"}
HISTORICAL_PHASE1 = {"rr": "20261202T055451Z-phase1", "rrsub": "20261202T090559Z-phase1",
                     "sym": "20261202T124117Z-phase1"}
A2_RERUN = ("rr", "rrsub")
KINDS = ["kummer", "dickson", "isogeny"]
MASTER = "0x52454c4c45414453"
STUDY = "REL-LEADS-20261202"
EXIT_CUSTODY = 3


def rng_for(name):
    h = hashlib.sha256(f"{MASTER}|{STUDY}|1|all|analysis|{name}".encode()).digest()
    return random.Random(int.from_bytes(h[:8], "big"))


def boot_ci(logs, rng, n=10000):
    if len(logs) < 2:
        return None
    k = len(logs)
    st = sorted(sum(logs[rng.randrange(k)] for _ in range(k)) / k for _ in range(n))
    return [math.exp(st[int(0.025 * n)]), math.exp(st[int(0.975 * n) - 1])]


def ratio(a_rows, b_rows, keys, stream):
    """geomean of a/b max_cols over the given (already joined) keys; > 1 means b is narrower."""
    logs = [math.log(a_rows[k]["max_cols"] / b_rows[k]["max_cols"]) for k in keys]
    if not logs:
        return {"pairs": 0}
    return {"pairs": len(logs), "geomean": math.exp(sum(logs) / len(logs)),
            "ci95": boot_ci(logs, rng_for(stream)), "stream": stream}


def subset(keys, m, kind):
    return [k for k in keys if k[0] == m and (kind == "all" or k[1] == kind)]


def select_runs(root, phase, jobs, override):
    sel = {}
    for name, lead in LEADS.items():
        if name in override:
            sel[name] = {"dir": root / override[name], "role": "selected by --run"}
        elif phase == 1 and (jobs == 2 or name not in A2_RERUN):
            sel[name] = {"dir": root / "runs" / lead / HISTORICAL_PHASE1[name],
                         "role": "2026-12-02 sweep (--jobs 2)" if jobs == 2 else
                                 "historical reference: 2026-12-02 sweep at --jobs 2, not rerun under A2"}
        else:
            cands = []
            for d in sorted((root / "runs" / lead).glob(f"*-phase{phase}")):
                if not (d / "verdict.json").exists():
                    continue
                if int(json.loads((d / "manifest.json").read_bytes()).get("jobs") or 1) == jobs:
                    cands.append(d)
            if len(cands) > 1:
                raise C.CustodyError(f"{name}: {len(cands)} phase-{phase} runs at --jobs {jobs} with a verdict "
                                     f"({[c.name for c in cands]}); choose one with --run")
            sel[name] = ({"dir": cands[0], "role": f"phase-{phase} run at --jobs {jobs}"} if cands else
                         {"dir": None, "role": "pending: no completed run at this setting"})
    return sel


def analyze(root, phase, jobs, override=None, spec_dir=None, pinned=C.PINNED, historical_summary=None):
    root = Path(root)
    sel = select_runs(root, phase, jobs, override or {})
    runs, arms = {}, {}
    for name, s in sel.items():
        if s["dir"] is None:
            continue
        r = C.open_run(s["dir"], spec_dir or root, pinned)
        if r.verdict is None:
            raise C.CustodyError(f"{name}: selected run {r.path.name} has no verdict")
        if r.manifest.get("phase") != phase:
            raise C.CustodyError(f"{name}: selected run {r.path.name} is phase {r.manifest.get('phase')}")
        runs[name] = r
        arms[name] = {"baseline": C.load_arm(r, "baseline", pinned["p"]), "lead": C.load_arm(r, "lead", pinned["p"])}
    out = {"schema": "rel-leads-l1-within-run/v1", "phase": phase, "jobs_selection": jobs,
           "runs": {n: {"role": s["role"], **(runs[n].identity() if n in runs else {"run": None})}
                    for n, s in sel.items()}}
    # replay across the raw arms: fail closed
    names = list(runs)
    rep = []
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            a, b = names[i], names[j]
            r = C.replay(arms[a]["baseline"], arms[b]["baseline"], f"raw arms {a} vs {b}")
            rep.append({"a": a, "b": b, **r})
    out["replay_raw_arms"] = rep
    if any(r["mismatches"] for r in rep):
        out["status"] = "FAILED: raw-arm replay mismatch; no ratio computed"
        return out, False
    out["status"] = "ok"
    # per-run, within-run results
    per = {}
    for n, r in runs.items():
        base, lead = arms[n]["baseline"], arms[n]["lead"]
        keys = C.join(base, lead, f"{n}: lead vs its own raw arm")
        bc, lc = C.completed(base), C.completed(lead)
        ms = sorted({k[0] for k in base["rows"]} | {k[0] for k in lead["rows"]})
        table = []
        for m in ms:
            for kind in KINDS + ["all"]:
                kk = subset(keys, m, kind)
                row = {"m": m, "kind": kind,
                       f"raw_over_{n}": ratio(bc, lc, kk, f"l1-within|{n}|phase{phase}|jobs{r.jobs}|m{m}|{kind}"),
                       "max_N_raw": max((k[2] * m for k in subset(list(bc), m, kind)), default=None),
                       f"max_N_{n}": max((k[2] * m for k in subset(list(lc), m, kind)), default=None),
                       "completed_raw": len(subset(list(bc), m, kind)),
                       f"completed_{n}": len(subset(list(lc), m, kind))}
                table.append(row)
        per[n] = {"verdict": {k: r.verdict.get(k) for k in ("verdict", "reasons", "carried_m")},
                  "cells": {"baseline": base["cells"], "lead": lead["cells"]}, "table": table}
    out["within_run"] = per
    # cross-run diagnostics, same jobs setting only
    diag = []
    for a, b in (("sym", "rr"), ("sym", "rrsub"), ("rr", "rrsub")):
        if a in runs and b in runs:
            if runs[a].jobs != runs[b].jobs:
                diag.append({"a": a, "b": b, "skipped": f"different jobs settings ({runs[a].jobs}, {runs[b].jobs})"})
                continue
            la, lb = arms[a]["lead"], arms[b]["lead"]
            keys = C.join(la, lb, f"cross-run {a} vs {b}")
            ca, cb = C.completed(la), C.completed(lb)
            rows = []
            for m in sorted({k[0] for k in keys}):
                rows.append({"m": m, "kind": "all",
                             f"{a}_over_{b}": ratio(ca, cb, subset(keys, m, "all"),
                                                    f"l1-crossrun|{a}|{b}|phase{phase}|jobs{runs[a].jobs}|m{m}")})
            diag.append({"a": a, "b": b, "label": "CROSS-RUN DIAGNOSTIC: lead arms of two different runs; "
                         "not a gate, not a within-run comparison", "table": rows})
    out["cross_run_diagnostics"] = diag
    if phase == 1 and jobs == 2 and not override:
        out["d7_union_pairing"] = d7(runs, arms, historical_summary)
    return out, True


def d7(runs, arms, historical_summary):
    """Recompute the 2026-12-02 pooled raw/x pairs (union of the three raw arms, first run wins, in the
    order rr, rrsub, sym) and count the pairs whose raw row did not complete in x's own run."""
    union, origin = {}, {}
    for n in ("rr", "rrsub", "sym"):
        for k, r in C.completed(arms[n]["baseline"]).items():
            if k not in union:
                union[k], origin[k] = r, n
    hist = {}
    if historical_summary:
        for row in historical_summary["table"]:
            if row["kind"] == "all":
                hist[row["m"]] = row
    res = []
    for n in ("rr", "rrsub", "sym"):
        lc = C.completed(arms[n]["lead"])
        own = C.completed(arms[n]["baseline"])
        for m in sorted({k[0] for k in lc}):
            uk = [k for k in sorted(set(union) & set(lc)) if k[0] == m]
            logs = [math.log(union[k]["max_cols"] / lc[k]["max_cols"]) for k in uk]
            foreign = [k for k in uk if k not in own]
            h = (hist.get(m) or {}).get(f"raw_over_{n}") or {}
            entry = {"lead": n, "m": m, "union_pairs": len(uk),
                     "union_geomean": math.exp(sum(logs) / len(logs)) if logs else None,
                     "pairs_with_raw_row_from_another_run": len(foreign),
                     "foreign_raw_origin": sorted({origin[k] for k in foreign}),
                     "foreign_keys": [list(k) for k in foreign]}
            if h:
                entry["historical_pairs"] = h.get("pairs")
                entry["historical_geomean"] = h.get("geomean")
                entry["matches_historical"] = (h.get("pairs") == len(uk) and
                                               (not logs or abs(h["geomean"] - entry["union_geomean"]) < 1e-12))
            res.append(entry)
    return res


def fmt(d):
    if not d or not d.get("pairs"):
        return "–"
    ci = d.get("ci95")
    return f"{d['geomean']:.2f}" + (f" [{ci[0]:.2f}, {ci[1]:.2f}]" if ci else "") + f" (n={d['pairs']})"


def markdown(out):
    L = [f"# L1 within-run analysis, phase {out['phase']}, run selection --jobs {out['jobs_selection']}", "",
         "`[pcc:unverified]`; toy parameters (p = 786433); no speed claim and no claim about rho. Written by "
         "`analyze.py` from rows authenticated by `custody.py`. Ratios pair each lead arm only with the raw "
         "arm of its own run.", "", f"Status: **{out['status']}**", "", "## Runs", "",
         "| lead | role | run | jobs | verdict | cells read from |", "|---|---|---|--:|---|---|"]
    for n, r in out["runs"].items():
        L.append(f"| {n} | {r['role']} | {r.get('run') or '–'} | {r.get('jobs', '–')} | "
                 f"{r.get('verdict') or '–'} | {r.get('cells_source', '–')} |")
    L += ["", "## Replay across the raw arms", ""]
    for r in out["replay_raw_arms"]:
        L.append(f"- {r['a']} vs {r['b']}: {r['compared']} rows completed in both, {len(r['mismatches'])} mismatches")
    for n, d in out.get("within_run", {}).items():
        role = out["runs"][n]["role"]
        L += ["", f"## {n}: {role}", "",
              f"Runner verdict: **{d['verdict']['verdict']}**: " + "; ".join(d["verdict"]["reasons"]), "",
              "Planned-row accounting (tower rows; both arms):", "",
              "| cell | arm | status | planned | completed | failed | timed out | not attempted | censored |",
              "|---|---|---|--:|--:|--:|--:|--:|--:|"]
        for arm in ("baseline", "lead"):
            for cid, c in d["cells"][arm].items():
                if "planned" not in c:
                    L.append(f"| {cid} | {arm} | {c['status']} | | | | | | |")
                    continue
                L.append(f"| {cid} | {arm} | {c['status']} | {c['planned']} | {c['completed']} | {c['failed']} | "
                         f"{c['timed_out']} | {c['not_attempted']} | {c['censored']} |")
        L += ["", f"Within-run pairs, raw / {n} max_cols (> 1: {n} narrower), and reach inside this run:", "",
              f"| m | kind | raw/{n} | completed raw / {n} | max N raw / {n} |", "|--:|---|---|---|---|"]
        for row in d["table"]:
            L.append(f"| {row['m']} | {row['kind']} | {fmt(row.get(f'raw_over_{n}'))} | "
                     f"{row['completed_raw']} / {row[f'completed_{n}']} | {row['max_N_raw']} / {row[f'max_N_{n}']} |")
    pend = [n for n, r in out["runs"].items() if r.get("run") is None]
    if pend:
        L += ["", "## Pending", ""] + [f"- {n}: {out['runs'][n]['role']}" for n in pend]
    if out.get("cross_run_diagnostics"):
        L += ["", "## Cross-run diagnostics (labelled; not within-run, not a gate)", ""]
        for d in out["cross_run_diagnostics"]:
            if "skipped" in d:
                L.append(f"- {d['a']} vs {d['b']}: skipped, {d['skipped']}")
                continue
            key = f"{d['a']}_over_{d['b']}"
            L.append(f"- {d['a']}/{d['b']} (lead arm of the {d['a']} run against lead arm of the {d['b']} run): " +
                     "; ".join(f"m = {r['m']}: {fmt(r[key])}" for r in d["table"]))
    if out.get("d7_union_pairing"):
        L += ["", "## D7: the 2026-12-02 pooled pairing (union of the raw arms)", "",
              "summary_phase1.json paired every lead with the union of the three runs' raw arms (first run "
              "wins). Recomputed here and checked against the committed file; `foreign` counts the pairs whose "
              "raw row did not complete in the lead's own run.", "",
              "| lead | m | union pairs | of which foreign | union geomean | matches summary_phase1.json |",
              "|---|--:|--:|--:|---|---|"]
        for e in out["d7_union_pairing"]:
            g = f"{e['union_geomean']:.4f}" if e["union_geomean"] else "–"
            L.append(f"| {e['lead']} | {e['m']} | {e['union_pairs']} | {e['pairs_with_raw_row_from_another_run']} | "
                     f"{g} | {e.get('matches_historical', '–')} |")
    return "\n".join(L) + "\n"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--phase", type=int, default=1)
    ap.add_argument("--jobs", type=int, default=2, choices=[1, 2])
    ap.add_argument("--run", action="append", default=[], help="NAME=DIR relative to this directory")
    args = ap.parse_args()
    override = dict(x.split("=", 1) for x in args.run)
    stem = f"phase{args.phase}_jobs{args.jobs}" + ("_override" if override else "")
    outdir = HERE / "analysis"
    outdir.mkdir(exist_ok=True)
    hist = None
    if args.phase == 1 and args.jobs == 2:
        hist = json.loads((HERE / "summary_phase1.json").read_bytes())
    try:
        out, ok = analyze(HERE, args.phase, args.jobs, override, historical_summary=hist)
    except C.CustodyError as e:
        fail = {"schema": "rel-leads-l1-within-run/v1", "phase": args.phase, "jobs_selection": args.jobs,
                "status": f"FAILED custody: {e}"}
        (outdir / f"{stem}.FAILED.json").write_text(json.dumps(fail, indent=1) + "\n")
        print(f"custody failure: {e}", file=sys.stderr)
        return EXIT_CUSTODY
    if not ok:
        (outdir / f"{stem}.FAILED.json").write_text(json.dumps(out, indent=1) + "\n")
        print(out["status"], file=sys.stderr)
        return EXIT_CUSTODY
    (outdir / f"{stem}.json").write_text(json.dumps(out, indent=1) + "\n")
    md = markdown(out)
    (outdir / f"{stem}.md").write_text(md)
    print(md)
    try:
        plot(out, outdir / stem)
    except ImportError as e:
        print("no plot:", e)
    return 0


STYLE = {"sym": ("#2a6f97", "s"), "rr": ("#c44536", "^"), "rrsub": ("#4d9078", "v")}


def plot(out, stem):
    import io
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    from PIL import Image
    fig, ax = plt.subplots(figsize=(6.4, 4.0))
    names = list(out["within_run"])
    for j, n in enumerate(names):
        pts = [(r["m"], r[f"raw_over_{n}"]) for r in out["within_run"][n]["table"]
               if r["kind"] == "all" and r[f"raw_over_{n}"].get("pairs")]
        if not pts:
            continue
        mm = [m + 0.08 * (j - 1) for m, _ in pts]
        g = [d["geomean"] for _, d in pts]
        lo = [d["geomean"] - (d["ci95"] or [d["geomean"]] * 2)[0] for _, d in pts]
        hi = [(d["ci95"] or [d["geomean"]] * 2)[1] - d["geomean"] for _, d in pts]
        role = out["runs"][n]["role"]
        ax.errorbar(mm, g, yerr=[lo, hi], marker=STYLE[n][1], ms=5, lw=1.2, capsize=3, color=STYLE[n][0],
                    ls="--" if role.startswith("historical") else "-",
                    label=f"raw / {n} (jobs {out['runs'][n]['jobs']})")
    ax.axhline(1.0, color="black", lw=0.6)
    ax.set_yscale("log", base=2)
    ax.set_xlabel("m (decomposition length)")
    ax.set_ylabel("within-run paired max_cols ratio, raw / lead\n(> 1: lead presentation narrower)")
    ax.set_title(f"L1 phase {out['phase']}, selection --jobs {out['jobs_selection']}: each lead against the raw "
                 "arm of its own run", fontsize=8.5)
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    for ext in ("svg", "pdf"):
        fig.savefig(f"{stem}.{ext}", dpi=150, metadata={"Date": None} if ext == "svg" else {"CreationDate": None})
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=72)
    buf.seek(0)
    Image.open(buf).convert("RGB").quantize(colors=64).save(f"{stem}.png", optimize=True)
    rep = plt.figure(figsize=(8.27, 11.69))
    rep.text(0.05, 0.97, markdown(out).replace("**", "").replace("`", ""), va="top", ha="left", fontsize=5.2,
             family="monospace")
    with PdfPages(f"{stem}_report.pdf", metadata={"CreationDate": None}) as pdf:
        pdf.savefig(rep)
        pdf.savefig(fig)
    plt.close(fig)
    plt.close(rep)


if __name__ == "__main__":
    sys.exit(main())
