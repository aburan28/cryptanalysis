#!/usr/bin/env python3
"""Control C1 (PREREG Amendment 2): the same arms at one rayon thread against the registered runs of the same seed.
Post hoc, one seed, no decision rule. Standard library only.
Usage: c1_summary.py CTRL1_DIR MEASURED_DIR summary.json OUT.json OUT.md"""
import csv, json, os, sys

CTRL, MEAS, SUMMARY, OUTJ, OUTM = sys.argv[1:6]
S = json.load(open(SUMMARY))
SEED = 2111440244


def rd(d, pas="1"):
    out = {}
    with open(os.path.join(d, "runs.tsv")) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["pass"] != pas or int(r["seed"]) != SEED:
                continue
            if r["exit"] != "0":
                out[(int(r["nb"]), r["arm"])] = {"exit": int(r["exit"]), "clock": float(r["wall_s"])}
                continue
            j = r["json"] if os.path.exists(r["json"]) else os.path.join(d, os.path.basename(r["json"]))
            out[(int(r["nb"]), r["arm"])] = {"exit": 0, "clock": float(r["wall_s"]), "j": json.load(open(j))}
    return out


def met(j):
    la = j["linear_algebra"]["stats"]["mulmods"]
    ic = j["field_ops"]["index_calculus"]["mul"]
    return {"total": la + ic, "la_s": j["linear_algebra"]["seconds"],
            "wall": j["factor_base"]["seconds"] + j["relations"]["seconds"] + j["linear_algebra"]["seconds"],
            "verified": j["index_calculus"].get("verified"), "recovered": j["index_calculus"].get("recovered")}


c1, m1 = rd(CTRL), rd(MEAS)
rows, md = [], ["| nb | arm | wall s, all cores | wall s, 1 thread | 1 thread / all | LA s, all cores | LA s, 1 thread | total equal | verified (1 thread) | 1-thread wall / rho model wall (registered median) | 1-thread wall / rho model wall (this run's own timing) |",
                "|---:|:--|---:|---:|---:|---:|---:|:--|:--|---:|---:|"]
byarm = {}
for (nb, arm), d in sorted(c1.items()):
    if arm == "rhop":
        continue
    if d["exit"] != 0:
        md.append(f"| {nb} | {arm} | - | not measured / failed (exit {d['exit']}, {d['clock']:.0f} s) | | | | | | | |")
        rows.append({"nb": nb, "arm": arm, "status": f"exit {d['exit']}"})
        continue
    a, b = met(d["j"]), met(m1[(nb, arm)]["j"])
    rp = c1.get((nb, "rhop"))
    own = rp["j"]["rho"]["prediction"]["predicted_seconds"] if rp and rp["exit"] == 0 else None
    reg = S["per_nb"][str(nb)]["rho_model_wall_median"]
    row = {"nb": nb, "arm": arm, "wall_default": b["wall"], "wall_1t": a["wall"], "ratio": a["wall"] / b["wall"], "la_default": b["la_s"], "la_1t": a["la_s"],
           "total_equal": a["total"] == b["total"], "verified": a["verified"], "over_registered_model_wall": a["wall"] / reg,
           "over_own_model_wall": a["wall"] / own if own else None, "own_model_wall": own, "registered_model_wall": reg}
    rows.append(row)
    byarm[(nb, arm)] = row
    md.append(f"| {nb} | {arm} | {b['wall']:.1f} | {a['wall']:.1f} | {row['ratio']:.2f} | {b['la_s']:.1f} | {a['la_s']:.1f} | {a['total'] == b['total']} | {a['verified']} | "
              f"{row['over_registered_model_wall']:.2f} | {('%.2f' % row['over_own_model_wall']) if own else '-'} |")

# single-seed, one-thread ratios of the headline pair against the walk and the unfolded arm
extra = []
for nb in sorted({k[0] for k in byarm}):
    f = byarm.get((nb, "arm2f_a0.80_L2")); u = byarm.get((nb, "arm2_a0.80_L2")); w = byarm.get((nb, "walk"))
    if f and w:
        extra.append(f"nb {nb}: folded/walk wall at one thread {f['wall_1t'] / w['wall_1t']:.3f}")
    if f and u:
        extra.append(f"nb {nb}: folded/unfolded wall at one thread {f['wall_1t'] / u['wall_1t']:.3f}")
line = "; ".join(extra) if extra else "no complete pair"
for nb in sorted({k[0] for k in byarm}):
    f = byarm.get((nb, "arm2f_a0.80_L2"))
    if f:
        line += f"; nb {nb} folded alpha 0.80 wall {f['wall_1t']:.1f} s at one thread vs {f['wall_default']:.1f} s on all cores, {f['over_registered_model_wall']:.2f}x the registered rho model wall"
json.dump({"seed": SEED, "rows": rows, "line": line}, open(OUTJ, "w"), indent=1)
open(OUTM, "w").write("Seed 2111440244 only; counted totals are thread-independent (column 'total equal').\n\n" + "\n".join(md) + "\n\n" + line + "\n")
print(open(OUTM).read())
