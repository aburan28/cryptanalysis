#!/usr/bin/env python3
"""Post-hoc, descriptive supplement for the order-14 fold study (hec-decomp-fold14-20261207). NOT a decision rule.

Reads the same measured runs.tsv and the same per-nb seed sets that decomp_fold14_summary.py used and shows how far the
registered comparison depends on how inversions and the factor-base charge are weighed. Note, verified on every run
that carries the three counters (106 of 106): field_ops.index_calculus.{mul,inv} = factor_base.{mul,inv} +
relations.{mul,inv} exactly, so the registered total (LA mulmods + index_calculus.mul) and the registered S_w already
include the factor-base counters (corrected 2026-12-07 after an independent fact-check found an earlier version of this
file adding them a second time).

  S1  the factor-base share of the registered total and the stage shares of the headline fold-14 wall,
  S2  the inversions of the index-calculus arms (index_calculus.inv, which includes the factor base's) against each rho
      model's inversions: ratios (total + I x inversions) / (model products + I x model inversions) at I = 0, 8, 32 and
      infinity, the break-even weight I* at which the ratio is 1, and the total without the factor-base products (the
      plan's place count is charged to every arm; PREREG disclosure (d)). This is the registered S_w without its
      200 x relations term; registered: inversions are reported separately, never converted into products,
  S3  the rho models' wall recomputed with pooled seconds per group operation and per Frobenius (rho) application
      (medians over all model runs) instead of each run's own 64-addition timing, which is noisy; the rhopa wall keeps
      its 7 rho applications per step.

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
        ic_mul, ic_inv = get(fo, "index_calculus", "mul"), get(fo, "index_calculus", "inv")
        fb_mul, fb_inv = get(fo, "factor_base", "mul"), get(fo, "factor_base", "inv")
        assert ic_mul is not None and fb_mul is not None and ic_mul >= fb_mul, "index_calculus counters must include the factor base"
        out.append({"total": la + ic_mul, "fb_mul": fb_mul, "ic_inv": ic_inv, "fb_inv": fb_inv,
                    "fb_s": get(d, "factor_base", "seconds"), "rel_s": get(d, "relations", "seconds"), "la_s": get(d, "linear_algebra", "seconds"),
                    "wall": get(d, "factor_base", "seconds") + get(d, "relations", "seconds") + get(d, "linear_algebra", "seconds")})
    return out


def model_rows(nb, arm):
    rs = []
    for s in SEEDS[nb]:
        d = runs[(nb, s, arm)]
        p = d["rho"]["prediction"]
        ops, spo, spf = p["expected_group_ops"], p["seconds_per_group_op"], p.get("seconds_per_frobenius") or 0.0
        m = ((p["predicted_seconds"] / ops - spo) / spf) if spf else 0.0     # Frobenius (rho) applications per step: 0 for rhop, 7 for rhopa
        rs.append({"ops": ops, "mul": ops * d["field_ops"]["c_j"]["add_mul"], "inv": ops * d["field_ops"]["c_j"]["add_inv"],
                   "spo": spo, "spf": spf, "m": m, "wall": p["predicted_seconds"]})
    return rs


rho = {m: {nb: model_rows(nb, m) for nb in S["nbs"]} for m in ("rhop", "rhopa")}
all_models = [x for m in rho.values() for rs in m.values() for x in rs]
pooled_spo = med(x["spo"] for x in all_models)
pooled_spf = med(x["spf"] for rs in rho["rhopa"].values() for x in rs)
res = {"pooled_sec_per_group_op": pooled_spo, "pooled_sec_per_frobenius": pooled_spf,
       "sec_per_group_op_min": min(x["spo"] for x in all_models), "sec_per_group_op_max": max(x["spo"] for x in all_models),
       "n_model_runs": len(all_models), "rows": []}
md = ["| nb | arm | model | total (registered) | factor-base products | FB / total | total / model (registered) | (total − FB products) / model | inversions (index_calculus, incl. FB) / model | ratio at I=8 | at I=32 | at I→∞ | break-even I* | wall s | wall / model wall (registered) | wall / model wall (pooled) |",
      "|---:|:--|:--|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|"]
stage = ["| nb | headline fold-14 arm | FB s | relations s | LA s | FB share of wall | FB products share of total |", "|---:|:--|---:|---:|---:|---:|---:|"]
for nb in S["nbs"]:
    names = [("fold-14 headline", HEAD[nb]["arm2f14"]), ("fold-2 headline", HEAD[nb]["arm2f"])] + \
            [(f"fixed {a.split('_')[1]}", a) for a in FIXED if a not in (HEAD[nb]["arm2f14"], HEAD[nb]["arm2f"])] + [("walk", "walk")]
    for label, arm in names:
        rows = arm_row(nb, arm)
        if not rows:
            continue
        tot, fbm = med(x["total"] for x in rows), med(x["fb_mul"] for x in rows)
        inv = med(x["ic_inv"] for x in rows)
        wall = med(x["wall"] for x in rows)
        if label == "fold-14 headline":
            fbs, rels, las = (med(x[k] for x in rows) for k in ("fb_s", "rel_s", "la_s"))
            stage.append(f"| {nb} | `{arm}` | {fbs:.2f} | {rels:.2f} | {las:.2f} | {fbs / wall:.3f} | {fbm / tot:.3f} |")
        for m in ("rhopa", "rhop"):
            rm = rho[m][nb]
            r_mul, r_inv = med(x["mul"] for x in rm), med(x["inv"] for x in rm)
            r_wall_reg = med(x["wall"] for x in rm)
            r_wall_pool = med(x["ops"] * (pooled_spo + x["m"] * pooled_spf) for x in rm)
            wi = lambda I: (tot + I * inv) / (r_mul + I * r_inv)
            row = {"nb": nb, "label": label, "arm": arm, "model": m, "total": tot, "fb_mul": fbm, "fb_over_total": fbm / tot,
                   "total_over_model": tot / r_mul, "total_without_fb_over_model": (tot - fbm) / r_mul,
                   "inv": inv, "model_inv": r_inv, "inv_over_model": inv / r_inv,
                   "w8": wi(8), "w32": wi(32), "winf": inv / r_inv, "wall": wall,
                   "breakeven_I": ((r_mul - tot) / (inv - r_inv)) if (tot < r_mul and inv > r_inv) else None,
                   "below_at_every_I": bool(tot < r_mul and inv <= r_inv),
                   "wall_over_model_registered": wall / r_wall_reg, "wall_over_model_pooled": wall / r_wall_pool}
            res["rows"].append(row)
            be = f"{row['breakeven_I']:.0f}" if row["breakeven_I"] is not None else ("none (below at every I)" if row["below_at_every_I"] else "n/a")
            md.append(f"| {nb} | {label} `{arm}` | {m} | {tot:.3g} | {fbm:.2g} | {fbm / tot:.3f} | {row['total_over_model']:.3f} | {row['total_without_fb_over_model']:.3f} | "
                      f"{row['inv_over_model']:.2f} | {row['w8']:.2f} | {row['w32']:.2f} | {row['winf']:.2f} | {be} | {wall:.1f} | "
                      f"{row['wall_over_model_registered']:.3f} | {row['wall_over_model_pooled']:.3f} |")
res["model_wall_pooled"] = {m: {str(nb): med(x["ops"] * (pooled_spo + x["m"] * pooled_spf) for x in rho[m][nb]) for nb in S["nbs"]} for m in rho}
res["model_wall_registered"] = {m: {str(nb): med(x["wall"] for x in rho[m][nb]) for nb in S["nbs"]} for m in rho}
json.dump(res, open(OUTJ, "w"), indent=1)
hdr = (f"Pooled seconds per rho group operation (median of {res['n_model_runs']} rhop and rhopa runs): {pooled_spo:.3g}; "
       f"range {res['sec_per_group_op_min']:.3g} - {res['sec_per_group_op_max']:.3g} "
       f"({res['sec_per_group_op_max'] / res['sec_per_group_op_min']:.1f}x); pooled seconds per Frobenius application (median of the rhopa runs): {pooled_spf:.3g}. "
       "The pooled wall column applies these two numbers to both models; `rhopa` keeps its 7 Frobenius applications per step.\n\n")
note = ("Registered `total` = linear_algebra.stats.mulmods + field_ops.index_calculus.mul, and `index_calculus.{mul,inv}` = `factor_base.{mul,inv}` + `relations.{mul,inv}` "
        "(checked on all 106 runs that carry the three counters), so the factor-base counters are already inside the total and inside the registered S_w; "
        "nothing is added twice here. 'ratio at I' = (total + I x inversions) / (model products + I x model inversions): the registered S_w without its 200 x relations term.\n\n")
open(OUTM, "w").write("## S1-S3 (post hoc, descriptive; not decision rules)\n" + hdr + note + "\n".join(md) + "\n\n### Stage shares of the fold-14 headline\n" + "\n".join(stage) + "\n")
print(open(OUTM).read())
