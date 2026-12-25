#!/usr/bin/env python3
"""Post-hoc, descriptive supplement for the fold A/B (hec-decomp-fold-20261207). NOT a decision rule.

Reads the measured run JSON that decomp_fold_summary.py already read (same runs.tsv, same per-nb seed set
from summary.json) and adds three things the pre-registered definitions leave out, so a reader can see how
far each conclusion depends on them:

  S1  factor-base products and inversions (the registered `total` is LA mulmods + index_calculus.mul only),
  S2  inversions of the index-calculus arms against the rho model's inversions (registered: reported
      separately, never converted into products); ratios at inversion weights I = 0, 8, 32 and infinity,
  S3  the rho model's wall time re-computed with one pooled seconds-per-group-operation (median over all
      rhop runs) instead of each run's own 64-addition timing, which is noisy.

Usage: supplement.py MEASURED_DIR summary.json OUT.json OUT.md   (standard library only)
"""
import csv, json, os, statistics as st, sys

D, SUMMARY, OUTJ, OUTM = sys.argv[1:5]
S = json.load(open(SUMMARY))
SEEDS = {int(k): v for k, v in S["seeds_by_nb"].items()}
HEAD = {int(k): v for k, v in S["headline"].items()}
FIXED = ["arm2f_a0.70_L2", "arm2f_a0.75_L2", "arm2f_a0.80_L2"]


def get(d, *ks):
    for k in ks:
        if not isinstance(d, dict) or k not in d:
            return None
        d = d[k]
    return d


runs = {}
with open(os.path.join(D, "runs.tsv")) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        if r["pass"] == "1" and r["exit"] == "0":
            j = r["json"] if os.path.exists(r["json"]) else os.path.join(D, os.path.basename(r["json"]))
            runs[(int(r["nb"]), int(r["seed"]), r["arm"])] = json.load(open(j))


def arm_row(nb, arm):
    out = []
    for s in SEEDS[nb]:
        d = runs.get((nb, s, arm))
        if d is None:
            return None
        fo = d["field_ops"]
        la = get(d, "linear_algebra", "stats", "mulmods")
        ic_mul, ic_inv = get(fo, "index_calculus", "mul"), get(fo, "index_calculus", "inv")
        fb_mul, fb_inv = get(fo, "factor_base", "mul"), get(fo, "factor_base", "inv")
        out.append({"total": la + ic_mul, "fb_mul": fb_mul, "ic_inv": ic_inv, "fb_inv": fb_inv,
                    "wall": get(d, "factor_base", "seconds") + get(d, "relations", "seconds") + get(d, "linear_algebra", "seconds")})
    return out


rho = {}
for nb in S["nbs"]:
    rs = []
    for s in SEEDS[nb]:
        d = runs[(nb, s, "rhop")]
        p = d["rho"]["prediction"]
        rs.append({"ops": p["expected_group_ops"], "mul": p["expected_group_ops"] * d["field_ops"]["c_j"]["add_mul"],
                   "inv": p["expected_group_ops"] * d["field_ops"]["c_j"]["add_inv"],
                   "sec_per_op": p["seconds_per_group_op"], "wall": p["predicted_seconds"]})
    rho[nb] = rs
pooled = st.median(x["sec_per_op"] for rs in rho.values() for x in rs)

med = st.median
res = {"pooled_sec_per_group_op": pooled,
       "sec_per_group_op_min": min(x["sec_per_op"] for rs in rho.values() for x in rs),
       "sec_per_group_op_max": max(x["sec_per_op"] for rs in rho.values() for x in rs), "rows": []}
md = ["| nb | arm | total (reg.) | FB mul | FB mul / total | total + FB / rho model | inversions IC / rho model | ratio at I=8 | at I=32 | at I→∞ | wall s | wall / rho wall (reg., per-run timing) | wall / rho wall (pooled s per op) |",
      "|---:|:--|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|"]
for nb in S["nbs"]:
    r_mul, r_inv = med(x["mul"] for x in rho[nb]), med(x["inv"] for x in rho[nb])
    r_wall_reg = med(x["wall"] for x in rho[nb])
    r_wall_pool = med(x["ops"] for x in rho[nb]) * pooled
    names = [("folded headline", HEAD[nb]["arm2f"]), ("unfolded headline", HEAD[nb]["arm2"])] + \
            [(f"fixed {a[6:11]}", a) for a in FIXED if a != HEAD[nb]["arm2f"]] + [("walk", "walk")]
    for label, arm in names:
        rows = arm_row(nb, arm)
        if not rows:
            continue
        tot, fbm = med(x["total"] for x in rows), med(x["fb_mul"] for x in rows)
        inv = med(x["ic_inv"] + x["fb_inv"] for x in rows)
        wall = med(x["wall"] for x in rows)
        wi = lambda I: (tot + fbm + I * inv) / (r_mul + I * r_inv)
        row = {"nb": nb, "label": label, "arm": arm, "total": tot, "fb_mul": fbm, "fb_over_total": fbm / tot,
               "total_plus_fb_over_rho": (tot + fbm) / r_mul, "inv": inv, "rho_inv": r_inv, "inv_over_rho": inv / r_inv,
               "w8": wi(8), "w32": wi(32), "winf": inv / r_inv, "wall": wall,
               "wall_over_rho_registered": wall / r_wall_reg, "wall_over_rho_pooled": wall / r_wall_pool}
        res["rows"].append(row)
        md.append(f"| {nb} | {label} `{arm}` | {tot:.3g} | {fbm:.2g} | {fbm / tot:.3f} | {row['total_plus_fb_over_rho']:.2f} | "
                  f"{row['inv_over_rho']:.2f} | {row['w8']:.2f} | {row['w32']:.2f} | {row['winf']:.2f} | {wall:.1f} | "
                  f"{row['wall_over_rho_registered']:.2f} | {row['wall_over_rho_pooled']:.2f} |")
res["rho_model_wall_pooled"] = {str(nb): med(x["ops"] for x in rho[nb]) * pooled for nb in S["nbs"]}
res["rho_model_wall_registered"] = {str(nb): med(x["wall"] for x in rho[nb]) for nb in S["nbs"]}
res["rho_sec_per_op_by_nb"] = {str(nb): [x["sec_per_op"] for x in rho[nb]] for nb in S["nbs"]}
json.dump(res, open(OUTJ, "w"), indent=1)
hdr = (f"Pooled seconds per rho group operation (median of {sum(len(v) for v in rho.values())} rhop runs): {pooled:.3g}; "
       f"range {res['sec_per_group_op_min']:.3g} - {res['sec_per_group_op_max']:.3g} "
       f"({res['sec_per_group_op_max'] / res['sec_per_group_op_min']:.1f}x).\n\n")
open(OUTM, "w").write("## S1-S3 (post hoc, descriptive; not decision rules)\n" + hdr + "\n".join(md) + "\n")
print(open(OUTM).read())
