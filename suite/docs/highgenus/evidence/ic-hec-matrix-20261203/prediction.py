#!/usr/bin/env python3
"""The index-calculus time prediction (`inspect`'s `ic_prediction`, the
refusal above --max-seconds) against the matrix's measured cells: for each
verified cell of the given sweep directories, `hec inspect` on the same
curve (model, genus, seed, and the field of a random curve) and the
predicted seconds over the cell's `seconds_total`. [pcc:unverified]
Usage: prediction.py <ca-ic binary> <out dir> [...]; writes prediction.json
and prediction.md next to the script."""
import json, os, subprocess, sys
here = os.path.dirname(os.path.abspath(__file__))
binary, dirs = sys.argv[1], sys.argv[2:]
rows = []
for d in dirs:
    for f in sorted(os.listdir(os.path.join(here, d))):
        if not f.endswith(".json"):
            continue
        try:
            v = json.load(open(os.path.join(here, d, f)))
        except Exception:
            continue
        for r in v.get("rows", []):
            if r.get("status") != "complete":
                continue
            args = [binary, "hec", "inspect", "--model", r["model"], "--genus", str(r["genus"]),
                    "--seed", str(r["seed"]), "--json"]
            if r["model"] == "superelliptic" and r.get("m"):
                args += ["--m", str(r["m"])]
            if r.get("source") == "random":
                args += ["--field", str(r["p"])]
            try:
                iv = json.loads(subprocess.run(args, capture_output=True, text=True, timeout=600).stdout)
            except Exception as e:
                print("inspect failed:", f, r["model"], r["genus"], e)
                continue
            pr = iv.get("ic_prediction") or {}
            rec = dict(dir=d, sweep=f[:-5], model=r["model"], m=r.get("m"), genus=r["genus"],
                       p=r.get("p"), seed=r.get("seed"), source=r.get("source"),
                       bound=r.get("bound"), predicted_bound=pr.get("bound"),
                       relations=r.get("relation_source"), predicted_relations=pr.get("relations"),
                       seconds_total=r.get("seconds_total"),
                       predicted_seconds=pr.get("predicted_seconds"))
            if rec["predicted_seconds"] and rec["seconds_total"]:
                rec["ratio"] = rec["predicted_seconds"] / rec["seconds_total"]
            rows.append(rec)
            print(f"{d}/{rec['sweep']:16} {rec['model']:13} g={rec['genus']:2} p={rec['p']} "
                  f"B={rec['bound']}/{rec['predicted_bound']} {rec['seconds_total']:.2f}s "
                  f"predicted {(rec['predicted_seconds'] or 0):.2f}s ratio {rec.get('ratio', 0):.2f}",
                  flush=True)
json.dump(rows, open(os.path.join(here, "prediction.json"), "w"), indent=1)
with open(os.path.join(here, "prediction.md"), "w") as md:
    md.write("| sweep | model | g | p | B (run / predicted) | run s | predicted s | ratio |\n")
    md.write("|:--|:--|--:|--:|:--|--:|--:|--:|\n")
    for r in rows:
        md.write(f"| {r['dir']}/{r['sweep']} | {r['model']}{'' if not r['m'] or r['model'] != 'superelliptic' else ' m=' + str(r['m'])} | {r['genus']} | {r['p']} | "
                 f"{r['bound']} / {r['predicted_bound']} | {r['seconds_total']:.2f} | "
                 f"{(r['predicted_seconds'] or 0):.2f} | {r.get('ratio', 0):.2f} |\n")
    big = [r for r in rows if r.get("ratio") and r["seconds_total"] >= 10]
    small = [r for r in rows if r.get("ratio") and r["seconds_total"] < 1]
    for name, sel in (("cells of at least 10 s", big), ("cells under 1 s", small), ("all cells", [r for r in rows if r.get("ratio")])):
        if sel:
            rs = sorted(r["ratio"] for r in sel)
            md.write(f"\n{name}: {len(sel)}, predicted/run from {rs[0]:.2f} to {rs[-1]:.2f}, median {rs[len(rs)//2]:.2f}\n")
print(open(os.path.join(here, "prediction.md")).read().split("\n\n", 1)[-1])
