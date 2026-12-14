#!/usr/bin/env python3
"""Row analysis for REPORT.md: reads the committed receipts and prints the
markdown tables. Non-arithmetic glue over rows the Rust instrument produced
(AGENTS.md, "Rust first", exception 3). It computes no mathematics."""
import json, sys, statistics, collections

SETS = ["kummer", "flat", "kernel", "random"]


def load(path):
    with open(path) as fh:
        doc = json.load(fh)
    return doc


def med(xs):
    return statistics.median(xs) if xs else None


def pick(rows, **kw):
    return [r for r in rows if all(r.get(k) == v for k, v in kw.items())]


def fmt(v):
    if v is None:
        return "—"
    if isinstance(v, float):
        return f"{v:g}"
    return str(v)


def wall_table(rows, p, target):
    out = []
    out.append(f"| m | \\|V\\| | presentation | vars | eqs | max deg | "
               + " | ".join(f"D {s}" for s in SETS) + " | "
               + " | ".join(f"width {s}" for s in SETS) + " |")
    out.append("| ---: | ---: | --- | ---: | ---: | ---: | "
               + " | ".join("---:" for _ in SETS) + " | "
               + " | ".join("---:" for _ in SETS) + " |")
    for m in (2, 3):
        for n in (4, 8, 16):
            for pres in ("dense", "qrs"):
                cells = {s: pick(rows, p=p, m=m, N=n, presentation=pres, set=s,
                                 target_kind=target) for s in SETS}
                oks = {s: [c for c in v if c.get("msolve_status") == "ok"]
                       for s, v in cells.items()}
                if not any(oks.values()):
                    continue
                any_ok = next(c for v in oks.values() if v for c in v)
                degs, widths = [], []
                for s in SETS:
                    v = oks[s]
                    if not v:
                        degs.append("—"); widths.append("—"); continue
                    d = med([c["solving_degree"] for c in v])
                    w = med([c["macaulay_width"] for c in v])
                    lb = any(c.get("solving_degree_is_lower_bound") for c in v)
                    degs.append(f"{int(d)}{'+' if lb else ''}")
                    widths.append(f"{int(w)}")
                out.append(f"| {m} | {n} | `{pres}` | {any_ok['nvars']} | "
                           f"{any_ok['n_equations']} | {any_ok['system_max_total_degree']} | "
                           + " | ".join(degs) + " | " + " | ".join(widths) + " |")
    return "\n".join(out)


def cost_table(rows, p, target):
    out = ["| m | \\|V\\| | set | dense D | qrs D | dense msolve s | qrs msolve s | qrs/dense time | dense width | qrs width |",
           "| ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |"]
    for m in (2, 3):
        for n in (4, 8, 16):
            for s in SETS:
                d = [c for c in pick(rows, p=p, m=m, N=n, presentation="dense", set=s,
                                     target_kind=target) if c.get("msolve_status") == "ok"]
                q = [c for c in pick(rows, p=p, m=m, N=n, presentation="qrs", set=s,
                                     target_kind=target) if c.get("msolve_status") == "ok"]
                if not d or not q:
                    continue
                dt = med([c["msolve_elapsed_s"] for c in d])
                qt = med([c["msolve_elapsed_s"] for c in q])
                ratio = f"{qt/dt:.1f}x" if dt and dt > 0 else ("n/a" if qt == 0 else "> 1")
                out.append(f"| {m} | {n} | `{s}` | {int(med([c['solving_degree'] for c in d]))} | "
                           f"{int(med([c['solving_degree'] for c in q]))} | {dt:g} | {qt:g} | {ratio} | "
                           f"{int(med([c['macaulay_width'] for c in d]))} | "
                           f"{int(med([c['macaulay_width'] for c in q]))} |")
    return "\n".join(out)


def controls(rows):
    n = len(rows)
    ok = [r for r in rows if r.get("msolve_status") == "ok"]
    status = collections.Counter(r.get("msolve_status") for r in rows)
    agree = collections.Counter(r.get("oracle_vs_msolve") for r in ok)
    eq_ok = sum(1 for r in ok if r.get("presentation_equivalence_ok"))
    oc_ok = sum(1 for r in ok if r.get("on_curve_control_ok"))
    planted = [r for r in ok if r.get("target_kind") == "planted"]
    planted_found = sum(1 for r in planted if r.get("planted_found_by_oracle"))
    lines = [f"- rows: **{n}**; status: " + ", ".join(f"`{k}` {v}" for k, v in sorted(status.items())),
             f"- oracle vs msolve on solved cells: " + ", ".join(f"`{k}` {v}" for k, v in sorted(agree.items())),
             f"- presentation-equivalence control: {eq_ok}/{len(ok)} pass",
             f"- on-curve control: {oc_ok}/{len(ok)} pass",
             f"- planted decomposition found by the exact oracle: {planted_found}/{len(planted)}"]
    return "\n".join(lines)


def replay(cur, pilot_path):
    try:
        pilot = [json.loads(l) for l in open(pilot_path) if l.strip()]
    except OSError:
        return "- pilot file not present; no replay comparison."
    by = {r["cell"]: r for r in cur if r.get("msolve_status") == "ok"}
    same_d = same_w = both = diff = 0
    for r in pilot:
        if r.get("msolve_status") != "ok":
            continue
        o = by.get(r["cell"])
        if not o:
            continue
        both += 1
        if o["solving_degree"] == r["solving_degree"]:
            same_d += 1
        if o["macaulay_width"] == r["macaulay_width"]:
            same_w += 1
        if (o["solving_degree"], o["macaulay_width"]) != (r["solving_degree"], r["macaulay_width"]):
            diff += 1
    return (f"- cells present in both runs: **{both}**; identical solving degree: "
            f"**{same_d}/{both}**; identical Macaulay width: **{same_w}/{both}**; "
            f"rows differing in either: **{diff}**")


def decisive(rows, p, target):
    out = ["| m | \\|V\\| | `kummer-qrs` D | `random-qrs` D | equal? | `kummer-qrs` width | `random-qrs` width | width ratio |",
           "| ---: | ---: | ---: | ---: | :---: | ---: | ---: | ---: |"]
    for m in (2, 3):
        for n in (4, 8, 16):
            k = [c for c in pick(rows, p=p, m=m, N=n, presentation="qrs", set="kummer",
                                 target_kind=target) if c.get("msolve_status") == "ok"]
            r = [c for c in pick(rows, p=p, m=m, N=n, presentation="qrs", set="random",
                                 target_kind=target) if c.get("msolve_status") == "ok"]
            if not k or not r:
                continue
            kd = med([c["solving_degree"] for c in k]); rd = med([c["solving_degree"] for c in r])
            kw = med([c["macaulay_width"] for c in k]); rw = med([c["macaulay_width"] for c in r])
            out.append(f"| {m} | {n} | {int(kd)} | {int(rd)} | {'yes' if kd == rd else 'NO'} | "
                       f"{int(kw)} | {int(rw)} | {rw/kw:.2f} |")
    return "\n".join(out)


if __name__ == "__main__":
    doc = load(sys.argv[1] if len(sys.argv) > 1 else "results-summary.json")
    rows = doc["rows"]
    primes = sorted({r["p"] for r in rows if "p" in r})
    print("## controls\n")
    print(controls(rows))
    print("\n## replay against the pilot run\n")
    print(replay(rows, "cells-pilot.jsonl"))
    for p in primes:
        for target in ("planted", "random"):
            print(f"\n## p = {p}, {target} targets: solving degree D and Macaulay width\n")
            print(wall_table(rows, p, target))
            print(f"\n## p = {p}, {target} targets: the decisive contrast\n")
            print(decisive(rows, p, target))
            print(f"\n## p = {p}, {target} targets: degree against cost\n")
            print(cost_table(rows, p, target))
    print("\n## reference arm\n")
    for ref in doc.get("reference_rho", []):
        print(f"- p = {ref['p']}, r = {ref['r']}: solved={ref['solved']}, "
              f"verified={ref['scalar_verified']}, matches fixture={ref['scalar_matches_fixture']}, "
              f"group ops={ref['group_ops']}, field mul={ref['field_mul']}, "
              f"field inv={ref['field_inv']}, field add={ref['field_add']}, "
              f"walk steps={ref['walk_steps']}, wall={ref['wall_s']}s")
