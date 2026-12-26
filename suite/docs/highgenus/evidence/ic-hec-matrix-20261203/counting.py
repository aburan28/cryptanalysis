#!/usr/bin/env python3
"""The point counter over F_{p^d} (zeta.rs, after the matrix): on every
curve whose order the gate study's `--order-from auto` arm counted
(table.json, 106 curves of six models), `hec inspect` with the binary
before the change and the binary after it, one after the other on the
same curve (model, genus, field, seed); the orders and their sources must
agree, and the wall times are compared. Extra cells: random hyperelliptic
curves over F_2 (the characteristic-2 path with h). Not benchmark records:
single runs on a shared container. [pcc:unverified]
Usage: counting.py <old binary> <new binary> [extra cells only: --extra];
writes counting.json and counting.md next to the script."""
import json, os, subprocess, sys, time

here = os.path.dirname(os.path.abspath(__file__))
old, new = sys.argv[1], sys.argv[2]


def args(model, g, p, seed):
    if model == "hyperelliptic":
        return ["--genus", str(g), "--p", str(p), "--source", "random", "--seed", str(seed)]
    if model.startswith("super-m"):
        return ["--model", "superelliptic", "--m", model[-1], "--genus", str(g),
                "--field", str(p), "--seed", str(seed)]
    if model == "trigonal":
        return ["--model", "trigonal", "--genus", str(g), "--field", str(p), "--seed", str(seed)]
    return ["--model", model, "--field", str(p), "--seed", str(seed)]


def run(binary, a):
    t0 = time.time()
    try:
        o = subprocess.run([binary, "hec", "inspect", *a, "--order-from", "auto", "--json"],
                           capture_output=True, text=True, timeout=900)
        v = json.loads(o.stdout)
    except Exception as e:
        return {"error": str(e)[:200], "seconds": time.time() - t0}
    return {"seconds": time.time() - t0, "order": v.get("order"),
            "order_source": v.get("order_source"),
            "curve": (v.get("shape") or {}).get("curve")}


cells = []
if "--extra" not in sys.argv:
    for r in json.load(open(os.path.join(here, "table.json"))):
        if r["auto"] == "counted":
            cells.append((r["model"], r["g"], r["p"], r["seed"]))
for g in (6, 8, 10, 12):
    for s in (1, 2):
        cells.append(("hyperelliptic", g, 2, s))

rows = []
for model, g, p, seed in cells:
    a = args(model, g, p, seed)
    ro, rn = run(old, a), run(new, a)
    rec = {"model": model, "genus": g, "p": p, "seed": seed, "args": a,
           "old_seconds": ro["seconds"], "new_seconds": rn["seconds"],
           "old_order": ro.get("order"), "new_order": rn.get("order"),
           "old_source": ro.get("order_source"), "new_source": rn.get("order_source"),
           "old_error": ro.get("error"), "new_error": rn.get("error"),
           "curve": rn.get("curve")}
    rec["same"] = (ro.get("error") is None and rn.get("error") is None
                   and ro.get("order") == rn.get("order")
                   and ro.get("order_source") == rn.get("order_source"))
    rows.append(rec)
    print(f"{model:13} g={g:2} p={p:6} s={seed} old {ro['seconds']:7.2f}s new {rn['seconds']:7.2f}s "
          f"same={rec['same']} {(rn.get('order_source') or rn.get('error') or '')[:40]}", flush=True)

json.dump(rows, open(os.path.join(here, "counting.json"), "w"), indent=1)
with open(os.path.join(here, "counting.md"), "w") as md:
    md.write("| model | g | p | seed | order source | before s | after s | same order |\n")
    md.write("|:--|--:|--:|--:|:--|--:|--:|:--|\n")
    for r in rows:
        md.write(f"| {r['model']} | {r['genus']} | {r['p']} | {r['seed']} | "
                 f"{(r['new_source'] or r['new_error'] or '')[:24]} | {r['old_seconds']:.2f} | "
                 f"{r['new_seconds']:.2f} | {'yes' if r['same'] else 'NO'} |\n")
    ok = [r for r in rows if r["same"]]
    counted = [r for r in ok if (r["new_source"] or "").startswith("L-polynomial")]
    md.write(f"\n{len(ok)} of {len(rows)} curves with the same order and source; "
             f"{len(counted)} counted. Total wall time of the counted ones: "
             f"{sum(r['old_seconds'] for r in counted):.1f} s before, "
             f"{sum(r['new_seconds'] for r in counted):.1f} s after.\n")
    for mdl in sorted({r["model"] for r in counted}):
        sel = [r for r in counted if r["model"] == mdl]
        md.write(f"- {mdl}: {len(sel)} curves, {sum(r['old_seconds'] for r in sel):.1f} s before, "
                 f"{sum(r['new_seconds'] for r in sel):.1f} s after\n")
print(open(os.path.join(here, "counting.md")).read().split("\n\n", 1)[-1])
