#!/usr/bin/env python3
"""Analysis of L2 (lift harvest): rates per lift against p, and the comparison
with the factor-base relations that mod-p line relations already give.

Reads results.json, writes summary.json and figures/l2_harvest.{svg,png,pdf}.
H-L2 survives if independent non-collinear relations appear at a per-lift
rate that does not fall with p (slope >= -0.5 in log p over b = 10..20) with
at least 5 such relations at b >= 16 (PROTOCOL.md section 2).
"""
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def upper95(k, n):
    """Exact one-sided 95% upper bound for a binomial rate with k successes in n trials."""
    if k == 0:
        return 1 - 0.05 ** (1 / n)
    lo, hi = k / n, 1.0
    for _ in range(80):
        mid = (lo + hi) / 2
        # P[X <= k | mid]
        s, term = 0.0, (1 - mid) ** n
        for i in range(k + 1):
            if i:
                term *= (n - i + 1) / i * mid / (1 - mid)
            s += term
        if s > 0.05:
            lo = mid
        else:
            hi = mid
    return hi


def main():
    res = json.load(open(HERE / "results.json"))
    rows = []
    for inst in res["instances"]:
        n = inst["lifts"]
        extra = inst["lifts_with_extra_points"]
        nc = inst["independent_not_collinear"]
        rows.append({
            "instance": inst["instance"], "p": inst["p"], "q": inst["q"], "log2_p": math.log2(inst["p"]),
            "fb_columns": inst["fb_columns"], "lifts": n,
            "p_extra_point": extra / n, "p_extra_point_upper95": upper95(extra, n),
            "rank_deficient_lifts": inst["lifts_rank_deficient"],
            "independent_relations": inst["independent_relations"],
            "independent_collinear": inst["independent_collinear"],
            "independent_not_collinear": nc,
            "not_collinear_rate_upper95": upper95(nc, n),
            "fb_relation_rank_from_lifts": inst["relation_rank_mod_q"],
            "distinct_fb_relations_from_lifts": inst["distinct_relations_mod_q"],
            "fb_relation_rank_from_mod_p_lines": inst["line_relation_rank_mod_q"],
            "relations_failed_mod_p": inst["relations_failed_mod_p"],
            "positive_control": inst["positive_control"],
        })
    big = [r for r in rows if r["log2_p"] >= 15.5]
    nc_big = sum(r["independent_not_collinear"] for r in big)
    pts = [(math.log(r["p"]), math.log(max(r["independent_not_collinear"], 0.5) / r["lifts"])) for r in rows]
    mx, my = sum(x for x, _ in pts) / len(pts), sum(y for _, y in pts) / len(pts)
    slope = sum((x - mx) * (y - my) for x, y in pts) / sum((x - mx) ** 2 for x, _ in pts)
    summary = {"schema": "rel-leads-l2-summary/v1", "rows": rows,
               "not_collinear_at_b_ge_16": nc_big,
               "slope_log_not_collinear_rate_vs_log_p (zero counts as 0.5)": slope,
               "H_L2_survives": bool(nc_big >= 5 and slope >= -0.5),
               "controls_all_found": all(r["positive_control"]["missed"] == 0 for r in rows),
               "all_relations_verified_mod_p": all(r["relations_failed_mod_p"] == 0 for r in rows)}
    (HERE / "summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    for r in rows:
        print(f"{r['instance']} p={r['p']:>8} |F|cols={r['fb_columns']:4d} P(extra)={r['p_extra_point']:.4f} "
              f"indep={r['independent_relations']:3d} (collinear {r['independent_collinear']:3d}, other "
              f"{r['independent_not_collinear']:2d}, upper95 {r['not_collinear_rate_upper95']:.1e}) "
              f"FB rank lifts={r['fb_relation_rank_from_lifts']:2d} vs mod-p lines={r['fb_relation_rank_from_mod_p_lines']:3d}")
    print("H-L2 survives:", summary["H_L2_survives"], "controls:", summary["controls_all_found"],
          "all verified mod p:", summary["all_relations_verified_mod_p"])
    try:
        plot(rows)
    except ImportError as e:
        print("no plot:", e, file=sys.stderr)


def plot(rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.9))
    b = [r["log2_p"] for r in rows]
    ax1.plot(b, [r["p_extra_point"] for r in rows], "o-", color="#2a6f97", label="P(harvest has a 3rd point)")
    rel = [r["independent_relations"] / r["lifts"] for r in rows]
    ax1.plot([x for x, v in zip(b, rel) if v > 0], [v for v in rel if v > 0], "s-", color="#c44536",
             label="independent relations / lift (all collinear)")
    zb = [x for x, v in zip(b, rel) if v == 0]
    if zb:
        ax1.plot(zb, [1e-6] * len(zb), "s", mfc="none", color="#c44536", label="0 relations found")
    ax1.plot(b, [r["not_collinear_rate_upper95"] for r in rows], "v--", color="#4d9078",
             label="non-collinear relations / lift (95% upper)")
    ax1.plot(b, [1.2 / r["p"] for r in rows], ":", color="#888888", label="1.2/p (lab xedni rate)")
    ax1.set_yscale("log")
    ax1.set_xlabel("log2 p")
    ax1.set_ylabel("per lift")
    ax1.set_title("L2: what 2,000 lifts per prime harvest")
    ax1.legend(frameon=False, fontsize=7)
    ax2.plot(b, [r["fb_relation_rank_from_lifts"] for r in rows], "s-", color="#c44536",
             label="FB relation rank from all lifts")
    ax2.plot(b, [r["fb_relation_rank_from_mod_p_lines"] for r in rows], "o-", color="#2a6f97",
             label="FB relation rank from mod-p lines")
    ax2.plot(b, [r["fb_columns"] for r in rows], ":", color="#888888", label="FB columns (needed ~ this)")
    ax2.set_yscale("symlog", linthresh=1)
    ax2.set_xlabel("log2 p")
    ax2.set_ylabel("rank mod q")
    ax2.set_title("relations among factor-base points")
    ax2.legend(frameon=False, fontsize=7)
    fig.tight_layout()
    out = HERE / "figures"
    out.mkdir(exist_ok=True)
    for ext in ("svg", "png", "pdf"):
        fig.savefig(out / f"l2_harvest.{ext}", dpi=(72 if ext == "png" else 150))


if __name__ == "__main__":
    main()
