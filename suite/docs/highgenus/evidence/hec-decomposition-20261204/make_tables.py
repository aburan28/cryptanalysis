#!/usr/bin/env python3
"""Assemble README tables from the frozen runner's raw JSON (pass 1 only) and
the frozen summarizer's summary.json. Presentation only; no decision logic."""
import os, csv, json, statistics as st, sys
AB, OUT = sys.argv[1], sys.argv[2]
S = json.load(open(f"{AB}/summary.json"))
chosen = {int(k): v for k, v in S["arm2_chosen"].items()}
runs = {}
for r in csv.DictReader(open(f"{AB}/measured/runs.tsv"), delimiter="\t"):
    if r["pass"] != "1" or r["exit"] != "0":
        continue
    runs[(int(r["nb"]), int(r["seed"]), r["arm"])] = json.load(open(r["json"] if os.path.exists(r["json"]) else f"{AB}/measured/" + os.path.basename(r["json"])))

def ic(d):
    la = d["linear_algebra"]; fo = d["field_ops"]["index_calculus"]
    tot = la["stats"]["mulmods"] + fo["mul"]
    wall = d["factor_base"]["seconds"] + d["relations"]["seconds"] + la["seconds"]
    return tot, wall, fo.get("inv", 0)

def rho(d):
    r = d["rho"]; cj = d["field_ops"]["c_j"]["add_mul"]
    model = r["prediction"]["expected_group_ops"] * cj
    return model, r["field_ops"]["mul"], r["seconds"], r["field_ops"]["inv"], r["group_ops"] / r["prediction"]["expected_group_ops"]

NBS = sorted({k[0] for k in runs}); SEEDS = sorted({k[1] for k in runs})
out = []
out.append("| nb | q (median) | walk total | Arm 2 total | Arm 2/walk | walk wall s | Arm 2 wall s | Arm 2/walk wall | rho model | Arm 2/rho model | rho measured mul | Arm 2/rho measured |")
out.append("|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
per_seed = []
for nb in NBS:
    cfg = chosen[nb]
    W = [ic(runs[(nb, s, "walk")]) for s in SEEDS]
    A = [ic(runs[(nb, s, cfg)]) for s in SEEDS]
    R = [rho(runs[(nb, s, "rho")]) for s in SEEDS]
    qs = [runs[(nb, s, "walk")]["shape"]["q"] for s in SEEDS]
    qmed = f"{int(st.median(qs))}"
    m = lambda xs: st.median(xs)
    wt, at = m([w[0] for w in W]), m([a[0] for a in A])
    ww, aw = m([w[1] for w in W]), m([a[1] for a in A])
    rm, rx = m([r[0] for r in R]), m([r[1] for r in R])
    rt = m([a[0] / w[0] for a, w in zip(A, W)]); rw = m([a[1] / w[1] for a, w in zip(A, W)])
    rr = m([a[0] / r[0] for a, r in zip(A, R)]); rxx = m([a[0] / r[1] for a, r in zip(A, R)])
    out.append(f"| {nb} | {qmed} | {wt:.3g} | {at:.3g} | {rt:.2f} | {ww:.1f} | {aw:.1f} | {rw:.2f} | {rm:.3g} | {rr:.2f} | {rx:.3g} | {rxx:.2f} |")
    for i, s in enumerate(SEEDS):
        per_seed.append((nb, s, W[i], A[i], R[i]))
t1 = "\n".join(out)
o2 = ["| nb | seed | walk total | Arm 2 total | ratio | walk wall s | Arm 2 wall s | ratio | both lower |", "|---:|---:|---:|---:|---:|---:|---:|---:|:--:|"]
for nb, s, w, a, r in per_seed:
    both = a[0] < w[0] and a[1] < w[1]
    o2.append(f"| {nb} | {s} | {w[0]:.3g} | {a[0]:.3g} | {a[0]/w[0]:.2f} | {w[1]:.1f} | {a[1]:.1f} | {a[1]/w[1]:.2f} | {'yes' if both else 'no'} |")
t2 = "\n".join(o2)
o3 = ["| nb | rho measured / model group ops, per seed | rho model wall s (predicted) | rho measured wall s | Arm 2 wall s | rho inv (measured) | Arm 2 inv |", "|---:|---|---:|---:|---:|---:|---:|"]
for nb in NBS:
    cfg = chosen[nb]
    R = [rho(runs[(nb, s, "rho")]) for s in SEEDS]
    A = [ic(runs[(nb, s, cfg)]) for s in SEEDS]
    o3.append(f"| {nb} | {', '.join(f'{r[4]:.2f}' for r in R)} | {st.median(runs[(nb, s, "rho")]["rho"]["prediction"]["predicted_seconds"] for s in SEEDS):.1f} | {st.median(r[2] for r in R):.1f} | {st.median(a[1] for a in A):.1f} | {st.median(r[3] for r in R):.3g} | {st.median(a[2] for a in A):.3g} |")
t3 = "\n".join(o3)
open(OUT, "w").write("## T1\n" + t1 + "\n\n## T2\n" + t2 + "\n\n## T3\n" + t3 + "\n")
print(open(OUT).read())
