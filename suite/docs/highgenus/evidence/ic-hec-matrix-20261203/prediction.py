#!/usr/bin/env python3
"""The index-calculus time prediction (`inspect`'s `ic_prediction`, the
refusal above --max-seconds) against the matrix's measured cells: for each
verified cell of the given sweep directories, `hec inspect` on the same
curve (model, genus, seed, and the field of a random curve) and the
predicted seconds over the cell's `seconds_total`. With `--after <binary>`
each cell is inspected with both binaries (the second, after the
random-class fix, recalibrates c_J on generic classes): both predictions,
both c_J and both order sources. [pcc:unverified]
Usage: prediction.py <ca-ic binary> [--after <ca-ic binary>] <out dir> [...];
writes prediction.json and prediction.md next to the script."""
import json, os, subprocess, sys
here = os.path.dirname(os.path.abspath(__file__))
argv = sys.argv[1:]
after = None
if "--after" in argv:
    i = argv.index("--after")
    after = argv[i + 1]
    del argv[i:i + 2]
binary, dirs = argv[0], argv[1:]


def inspect(b, args):
    try:
        iv = json.loads(subprocess.run([b] + args, capture_output=True, text=True, timeout=900).stdout)
    except Exception as e:
        return None, str(e)[:200]
    return iv, None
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
            args = ["hec", "inspect", "--model", r["model"], "--genus", str(r["genus"]),
                    "--seed", str(r["seed"]), "--json"]
            if r["model"] == "superelliptic" and r.get("m"):
                args += ["--m", str(r["m"])]
            if r.get("source") == "random":
                args += ["--field", str(r["p"])]
            iv, err = inspect(binary, args)
            if iv is None:
                print("inspect failed:", f, r["model"], r["genus"], err)
                continue
            pr = iv.get("ic_prediction") or {}
            rec = dict(dir=d, sweep=f[:-5], model=r["model"], m=r.get("m"), genus=r["genus"],
                       p=r.get("p"), seed=r.get("seed"), source=r.get("source"),
                       bound=r.get("bound"), predicted_bound=pr.get("bound"),
                       relations=r.get("relation_source"), predicted_relations=pr.get("relations"),
                       seconds_total=r.get("seconds_total"),
                       predicted_seconds=pr.get("predicted_seconds"))
            rec["c_j"] = pr.get("c_j")
            rec["order_source"] = (iv.get("order_source") or "")[:60]
            if rec["predicted_seconds"] and rec["seconds_total"]:
                rec["ratio"] = rec["predicted_seconds"] / rec["seconds_total"]
            line = ""
            if after:
                iv2, err2 = inspect(after, args)
                pr2 = (iv2 or {}).get("ic_prediction") or {}
                rec["after_predicted_seconds"] = pr2.get("predicted_seconds")
                rec["after_c_j"] = pr2.get("c_j")
                rec["after_order_source"] = ((iv2 or {}).get("order_source") or err2 or "")[:60]
                if rec["after_predicted_seconds"] and rec["seconds_total"]:
                    rec["after_ratio"] = rec["after_predicted_seconds"] / rec["seconds_total"]
                line = (f" | after {(rec['after_predicted_seconds'] or 0):.2f}s ratio "
                        f"{rec.get('after_ratio', 0):.2f} c_J {rec['c_j'] or 0:.0f} -> {rec['after_c_j'] or 0:.0f}")
            rows.append(rec)
            print(f"{d}/{rec['sweep']:16} {rec['model']:13} g={rec['genus']:2} p={rec['p']} "
                  f"B={rec['bound']}/{rec['predicted_bound']} {rec['seconds_total']:.2f}s "
                  f"predicted {(rec['predicted_seconds'] or 0):.2f}s ratio {rec.get('ratio', 0):.2f}{line}",
                  flush=True)
json.dump(rows, open(os.path.join(here, "prediction.json"), "w"), indent=1)
with open(os.path.join(here, "prediction.md"), "w") as md:
    head = "| sweep | model | g | p | B (run / predicted) | run s | predicted s | ratio |"
    rule = "|:--|:--|--:|--:|:--|--:|--:|--:|"
    if after:
        head += " c_J | after: predicted s | ratio | c_J |"
        rule += "--:|--:|--:|--:|"
    md.write(head + "\n" + rule + "\n")
    for r in rows:
        md.write(f"| {r['dir']}/{r['sweep']} | {r['model']}{'' if not r['m'] or r['model'] != 'superelliptic' else ' m=' + str(r['m'])} | {r['genus']} | {r['p']} | "
                 f"{r['bound']} / {r['predicted_bound']} | {r['seconds_total']:.2f} | "
                 f"{(r['predicted_seconds'] or 0):.2f} | {r.get('ratio', 0):.2f} |")
        if after:
            md.write(f" {r['c_j'] or 0:.0f} | {(r.get('after_predicted_seconds') or 0):.2f} | "
                     f"{r.get('after_ratio', 0):.2f} | {r.get('after_c_j') or 0:.0f} |")
        md.write("\n")
    for key, label in (("ratio", "predicted/run"), ("after_ratio", "after the fix, predicted/run")):
        if key == "after_ratio" and not after:
            continue
        big = [r for r in rows if r.get(key) and r["seconds_total"] >= 10]
        small = [r for r in rows if r.get(key) and r["seconds_total"] < 1]
        for name, sel in (("cells of at least 10 s", big), ("cells under 1 s", small), ("all cells", [r for r in rows if r.get(key)])):
            if sel:
                rs = sorted(r[key] for r in sel)
                md.write(f"\n{label}, {name}: {len(sel)}, from {rs[0]:.2f} to {rs[-1]:.2f}, median {rs[len(rs)//2]:.2f}\n")
    if after:
        moved = [r for r in rows if r.get("c_j") and r.get("after_c_j") and not 0.5 <= r["after_c_j"] / r["c_j"] <= 2]
        md.write(f"\nCells whose c_J moved by more than 2x: {len(moved)}\n")
        for r in moved:
            md.write(f"- {r['model']}{'' if not r['m'] or r['model'] != 'superelliptic' else ' m=' + str(r['m'])} genus {r['genus']} over F_{r['p']}: "
                     f"c_J {r['c_j']:.0f} -> {r['after_c_j']:.0f}, predicted {r['predicted_seconds']:.1f} s -> "
                     f"{r['after_predicted_seconds']:.1f} s, run {r['seconds_total']:.1f} s\n")
        changed = [r for r in rows if r["order_source"] != r.get("after_order_source")]
        md.write(f"\nCells whose order source changed: {len(changed)}\n")
        for r in changed:
            md.write(f"- {r['model']} genus {r['genus']} over F_{r['p']}: {r['order_source']} -> {r['after_order_source']}\n")
print(open(os.path.join(here, "prediction.md")).read().split("\n\n", 1)[-1])
