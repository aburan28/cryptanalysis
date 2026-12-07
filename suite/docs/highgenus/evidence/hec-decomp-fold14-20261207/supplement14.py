#!/usr/bin/env python3
"""Post-hoc, descriptive supplement for the order-14 fold study (hec-decomp-fold14-20261207). NOT a decision rule.

Reads the same measured runs.tsv and the same per-nb seed sets that decomp_fold14_summary.py used and adds what the
pre-registered `total` (LA mulmods + index_calculus.mul) leaves out, so a reader can see how far each conclusion
depends on it:

  S1  factor-base products and inversions, and the shares of the headline fold-14 wall by stage,
  S2  inversions of the index-calculus arms against each rho model's inversions, ratios at inversion weights
      I = 0, 8, 32 and infinity (registered: reported separately, never converted into products), and the break-even
      weight I* at which (total + FB products + I x inversions) of the arm equals the model's,
  S3  the rho models' wall recomputed with one pooled seconds-per-group-operation (median over all rhop runs)
      instead of each run's own 64-addition timing, which is noisy.

Usage: supplement14.py MEASURED_DIR summary.json OUT.json OUT.md   (standard library only)
"""
import csv, json, os, statistics as st, sys

D, SUMMARY, OUTJ, OUTM = sys.argv[1:5]
S = json.load(open(SUMMARY))
SEEDS = {int(k): v for k, v in S["seeds_by_nb"].items()}
HEAD = {int(k): v for k, v in S["headline"].items()}
FIXED = ["arm2f14_a0.75_L2", "arm2f_a0.75_L2"]
med = st.median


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
        out.append({"total": la + get(fo, "index_calculus", "mul"), "fb_mul": get(fo, "factor_base", "mul"),
                    "ic_inv": get(fo, "index_calculus", "inv"), "fb_inv": get(fo, "factor_base", "inv"),
                    "fb_s": get(d, "factor_base", "seconds"), "rel_s": get(d, "relations", "seconds"), "la_s": get(d, "linear_algebra", "seconds"),
                    "wall": get(d, "factor_base", "seconds") + get(d, "relations", "seconds") + get(d, "linear_algebra", "seconds")})
    return out


def model_rows(nb, arm):
    rs = []
    for s in SEEDS[nb]:
        d = runs[(nb, s, arm)]
        p = d["rho"]["prediction"]
        rs.append({"ops": p["expected_group_ops"], "mul": p["expected_group_ops"] * d["field_ops"]["c_j"]["add_mul"],
                   "inv": p["expected_group_ops"] * d["field_ops"]["c_j"]["add_inv"],
                   "sec_per_op": p["seconds_per_group_op"], "wall": p["predicted_seconds"]})
    return rs


rho = {m: {nb: model_rows(nb, m) for nb in S["nbs"]} for m in ("rhop", "rhopa")}
pooled = med(x["sec_per_op"] for rs in rho["rhop"].values() for x in rs)
res = {"pooled_sec_per_group_op": pooled,
       "sec_per_group_op_min": min(x["sec_per_op"] for rs in rho["rhop"].values() for x in rs),
       "sec_per_group_op_max": max(x["sec_per_op"] for rs in rho["rhop"].values() for x in rs), "rows": []}
md = ["| nb | arm | model | total (reg.) | FB mul | FB mul / total | total + FB / model | inversions IC / model | ratio at I=8 | at I=32 | at I→∞ | break-even I | wall s | wall / model wall (reg.) | wall / model wall (pooled s per op) |",
      "|---:|:--|:--|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|"]
stage = ["| nb | headline fold-14 arm | FB s | relations s | LA s | FB share of wall | FB mul share of total + FB |", "|---:|:--|---:|---:|---:|---:|---:|"]
for nb in S["nbs"]:
    names = [("fold-14 headline", HEAD[nb]["arm2f14"]), ("fold-2 headline", HEAD[nb]["arm2f"])] + \
            [(f"fixed {a.split('_')[1]}", a) for a in FIXED if a not in (HEAD[nb]["arm2f14"], HEAD[nb]["arm2f"])] + [("walk", "walk")]
    for label, arm in names:
        rows = arm_row(nb, arm)
        if not rows:
            continue
        tot, fbm = med(x["total"] for x in rows), med(x["fb_mul"] for x in rows)
        inv = med(x["ic_inv"] + x["fb_inv"] for x in rows)
        wall = med(x["wall"] for x in rows)
        if label == "fold-14 headline":
            fbs, rels, las = (med(x[k] for x in rows) for k in ("fb_s", "rel_s", "la_s"))
            stage.append(f"| {nb} | `{arm}` | {fbs:.2f} | {rels:.2f} | {las:.2f} | {fbs / wall:.3f} | {fbm / (tot + fbm):.3f} |")
        for m in ("rhopa", "rhop"):
            rm = rho[m][nb]
            r_mul, r_inv = med(x["mul"] for x in rm), med(x["inv"] for x in rm)
            r_wall_reg, r_wall_pool = med(x["wall"] for x in rm), med(x["ops"] for x in rm) * pooled
            wi = lambda I: (tot + fbm + I * inv) / (r_mul + I * r_inv)
            row = {"nb": nb, "label": label, "arm": arm, "model": m, "total": tot, "fb_mul": fbm, "fb_over_total": fbm / tot,
                   "total_plus_fb_over_model": (tot + fbm) / r_mul, "inv": inv, "model_inv": r_inv, "inv_over_model": inv / r_inv,
                   "w8": wi(8), "w32": wi(32), "winf": inv / r_inv, "wall": wall,
                   "breakeven_I": ((r_mul - (tot + fbm)) / (inv - r_inv)) if (tot + fbm < r_mul and inv > r_inv) else None,
                   "below_at_every_I": bool(tot + fbm < r_mul and inv <= r_inv),
                   "wall_over_model_registered": wall / r_wall_reg, "wall_over_model_pooled": wall / r_wall_pool}
            res["rows"].append(row)
            md.append(f"| {nb} | {label} `{arm}` | {m} | {tot:.3g} | {fbm:.2g} | {fbm / tot:.3f} | {row['total_plus_fb_over_model']:.2f} | "
                      f"{row['inv_over_model']:.2f} | {row['w8']:.2f} | {row['w32']:.2f} | {row['winf']:.2f} | "
                      f"{('%.1f' % row['breakeven_I']) if row['breakeven_I'] is not None else ('none (below at every I)' if row['below_at_every_I'] else 'n/a')} | {wall:.1f} | "
                      f"{row['wall_over_model_registered']:.2f} | {row['wall_over_model_pooled']:.2f} |")
res["model_wall_pooled"] = {m: {str(nb): med(x["ops"] for x in rho[m][nb]) * pooled for nb in S["nbs"]} for m in rho}
res["model_wall_registered"] = {m: {str(nb): med(x["wall"] for x in rho[m][nb]) for nb in S["nbs"]} for m in rho}
json.dump(res, open(OUTJ, "w"), indent=1)
hdr = (f"Pooled seconds per rho group operation (median of {sum(len(v) for v in rho['rhop'].values())} rhop runs): {pooled:.3g}; "
       f"range {res['sec_per_group_op_min']:.3g} - {res['sec_per_group_op_max']:.3g} "
       f"({res['sec_per_group_op_max'] / res['sec_per_group_op_min']:.1f}x). The pooled column applies this one time to both models' group operations.\n\n")
open(OUTM, "w").write("## S1-S3 (post hoc, descriptive; not decision rules)\n" + hdr + "\n".join(md) + "\n\n### Stage shares of the fold-14 headline\n" + "\n".join(stage) + "\n")
print(open(OUTM).read())
