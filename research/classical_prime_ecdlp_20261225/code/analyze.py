#!/usr/bin/env python3
"""Analyze the frozen ladder: OLS exponents, CI, space fits, ratios."""
import json, math, statistics, collections

RAW = "data/ladder_raw.json"
INST = "frozen_instances.json"
OUT = "data/analysis_summary.json"

def ols(rows, x_key, y_key, include_loso=True):
    xs = [math.log(r[x_key]) for r in rows]
    ys = [math.log(r[y_key]) for r in rows]
    n = len(xs)
    mx = sum(xs)/n; my = sum(ys)/n
    sxx = sum((x-mx)**2 for x in xs)
    sxy = sum((x-mx)*(y-my) for x,y in zip(xs,ys))
    slope = sxy/sxx
    intercept = my - slope*mx
    resid = [y - (intercept + slope*x) for x,y in zip(xs,ys)]
    rss = sum(e*e for e in resid)
    tss = sum((y-my)**2 for y in ys)
    r2 = 1 - rss/tss if tss else 1.0
    se = math.sqrt(rss/(n-2)/sxx) if n > 2 else float("nan")
    # normal 95% CI (n small; also report t-like wide interval via 2.0*se)
    ci = [slope - 1.96*se, slope + 1.96*se] if n > 2 else [None, None]
    # leave-one-size-out (top-level only)
    loso = {}
    if include_loso:
        sizes = sorted(set(r["bits"] for r in rows))
        for b in sizes:
            sub = [r for r in rows if r["bits"] != b]
            if len(sub) >= 3 and len(set(r["bits"] for r in sub)) >= 2:
                loso[str(b)] = ols(sub, x_key, y_key, include_loso=False)["slope"]
    return {"n": n, "slope": slope, "intercept": intercept, "r2": r2,
            "se_slope": se, "ci95_normal": ci, "leave_one_size_out": loso}

with open(RAW) as f:
    rows = json.load(f)["rows"]
with open(INST) as f:
    inst = json.load(f)

arms = collections.defaultdict(list)
for row in rows:
    arms[row["arm"]].append(row)

summary = {
    "schema": "classical-prime-ecdlp-analysis/v1",
    "input_sha256": {},
    "arms": {},
    "per_size": {},
    "ratios": {},
    "bm_probe": {},
    "structural_table": [],
}

import hashlib
for p in [RAW, INST]:
    summary["input_sha256"][p] = hashlib.sha256(open(p, "rb").read()).hexdigest()

for arm in ["bsgs", "rho", "direct", "bm_probe"]:
    rs = arms[arm]
    verified = [r for r in rs if r.get("verified")]
    if arm in ("bsgs", "rho"):
        fit_rows = rs
    elif arm == "direct":
        fit_rows = verified
    else:
        fit_rows = []
    entry = {
        "rows": len(rs),
        "verified": len(verified),
        "censored": sum(1 for r in rs if r.get("censored")),
        "space_field_words_median": statistics.median([r["space_field_words"] for r in rs]),
    }
    if len(fit_rows) >= 3:
        entry["fit_w16"] = ols(fit_rows, "r", "charged_fp_mul_eq_w16")
        entry["fit_w0"] = ols(fit_rows, "r", "charged_fp_mul_eq_w0")
        entry["fit_w32"] = ols(fit_rows, "r", "charged_fp_mul_eq_w32")
        if arm in ("bsgs", "rho"):
            entry["space_fit"] = ols(fit_rows, "r", "space_field_words")
    if arm == "direct":
        sub = [r for r in fit_rows if r["bits"] in (16, 20)]
        if len(sub) >= 3:
            entry["fit_w16_complete_16_20_only"] = ols(sub, "r", "charged_fp_mul_eq_w16")
    summary["arms"][arm] = entry

for arm in ["bsgs", "rho", "direct", "bm_probe"]:
    summary["per_size"][arm] = {}
    for bits in [16, 20, 24, 28, 32]:
        rs = [r for r in arms[arm] if r["bits"] == bits]
        vals = sorted(r["charged_fp_mul_eq_w16"] for r in rs)
        summary["per_size"][arm][str(bits)] = {
            "n": len(rs),
            "verified": sum(1 for r in rs if r.get("verified")),
            "censored": sum(1 for r in rs if r.get("censored")),
            "C16_median": statistics.median(vals),
            "C16_min": vals[0],
            "C16_max": vals[-1],
            "space_median": statistics.median([r["space_field_words"] for r in rs]),
            "elapsed_median_s": statistics.median([r["elapsed_seconds"] for r in rs]),
        }

# Paired ratios on identical (bits,target).
def pair_map(arm):
    return {(r["bits"], r["target_index"]): r for r in arms[arm] if r.get("verified")}
bs = pair_map("bsgs"); rh = pair_map("rho"); dr = pair_map("direct")
summary["ratios"]["rho_over_bsgs_by_size"] = {}
for bits in [16, 20, 24, 28, 32]:
    vals = [rh[(bits, t)]["charged_fp_mul_eq_w16"] / bs[(bits, t)]["charged_fp_mul_eq_w16"]
            for t in range(5) if (bits, t) in rh and (bits, t) in bs]
    summary["ratios"]["rho_over_bsgs_by_size"][str(bits)] = {
        "values": vals, "median": statistics.median(vals) if vals else None
    }
summary["ratios"]["direct_over_bsgs_verified"] = [
    {"bits": b, "target": t,
     "ratio_C16": dr[(b, t)]["charged_fp_mul_eq_w16"] / bs[(b, t)]["charged_fp_mul_eq_w16"]}
    for (b, t) in sorted(dr.keys())
]

# BM probe result and structural table.
bm = arms["bm_probe"]
summary["bm_probe"] = {
    "rows": len(bm),
    "all_linear_complexity_255": all(r["linear_complexity"] == 255 for r in bm),
    "all_full_rank_L": all(r["full_rank_L"] for r in bm),
    "L": 255,
}
for c in inst["curves"]:
    r = int(c["r"]); orb = int(c["ord_r_p"])
    summary["structural_table"].append({
        "bits": int(c["bits"]), "p": int(c["p"]), "r": r,
        "sqrt_r": int(math.isqrt(r)),
        "ord_r_p": orb,
        "ord_over_sqrt_r": orb / math.sqrt(r),
        "ord_over_r": orb / r,
    })

with open(OUT, "w") as f:
    json.dump(summary, f, indent=2, sort_keys=True)
    f.write("\n")

# Compact console report.
for arm in ["bsgs", "rho", "direct"]:
    e = summary["arms"][arm]
    print(f"{arm}: verified={e['verified']}/{e['rows']} censored={e['censored']}")
    if "fit_w16" in e:
        for w in ["fit_w0", "fit_w16", "fit_w32"]:
            f = e[w]
            print(f"  {w}: slope={f['slope']:.4f} se={f['se_slope']:.4f} "
                  f"CI95=({f['ci95_normal'][0]:.4f},{f['ci95_normal'][1]:.4f}) R2={f['r2']:.4f} n={f['n']}")
        print("  LOSO:", {k: round(v, 4) for k, v in e["fit_w16"]["leave_one_size_out"].items()})
    if "space_fit" in e:
        f = e["space_fit"]
        print(f"  space slope={f['slope']:.4f} CI95=({f['ci95_normal'][0]:.4f},{f['ci95_normal'][1]:.4f}) R2={f['r2']:.4f}")
print("bm_probe:", summary["bm_probe"])
print("ratios rho/bsgs median:", {k: round(v["median"], 3) for k, v in summary["ratios"]["rho_over_bsgs_by_size"].items()})
print("wrote", OUT)
