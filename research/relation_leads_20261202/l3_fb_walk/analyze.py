#!/usr/bin/env python3
"""Analysis of L3 (factor-base-step walks): paired cost ratios against r = 0.

For each instance q and arm r >= 1: the geometric mean over the 24 targets of
ops(r)/ops(0) (paired by target), its 95% percentile bootstrap interval
(10,000 resamples, seed from the manifest's analysis stream), and the
least-squares slope of log ratio against log(r + 1) (the birthday bound
predicts 1/2).  Writes summary.json and figures/l3_ratio.{svg,png,pdf}.
"""
import hashlib
import json
import math
import random
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
MASTER = "0x52454c4c45414453"
STUDY = "REL-LEADS-20261202"


def stream(name):
    h = hashlib.sha256(f"{MASTER}|{STUDY}|1|all|analysis|{name}".encode()).digest()
    return random.Random(int.from_bytes(h[:8], "big"))


def geomean(xs):
    return math.exp(sum(math.log(x) for x in xs) / len(xs))


def boot(logs, rng, n=10000):
    k = len(logs)
    stats = sorted(sum(logs[rng.randrange(k)] for _ in range(k)) / k for _ in range(n))
    return math.exp(stats[int(0.025 * n)]), math.exp(stats[int(0.975 * n) - 1])


def main():
    res = json.load(open(HERE / "results.json"))
    rng = stream("l3-bootstrap")
    summary = {"schema": "rel-leads-l3-summary/v1", "instances": []}
    for inst in res["instances"]:
        cells = inst["cells"]
        assert all(c["k_ok"] and c["k_matches_planted"] for c in cells), "a wrong logarithm"
        base = {c["target_index"]: c["ops"] for c in cells if c["r"] == 0}
        rows = []
        xs, ys = [], []
        for r in res["arms_r"]:
            cs = sorted((c for c in cells if c["r"] == r), key=lambda c: c["target_index"])
            logs = [math.log(c["ops"] / base[c["target_index"]]) for c in cs]
            lo, hi = boot(logs, rng) if r else (1.0, 1.0)
            gm = math.exp(sum(logs) / len(logs))
            rows.append({"r": r, "targets": len(cs), "mean_S": sum(c["S"] for c in cs) / len(cs),
                         "ratio_geomean": gm, "ratio_ci95": [lo, hi],
                         "ratio_over_sqrt_r_plus_1": gm / math.sqrt(r + 1),
                         "relations_mean": sum(c["relations"] for c in cs) / len(cs),
                         "cheaper_than_r0": hi < 1.0})
            if r:
                xs.append(math.log(r + 1))
                ys.append(math.log(gm))
        mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
        slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
        summary["instances"].append({"instance": inst["instance"], "q": inst["q"], "p": inst["p"],
                                     "dp_bits": inst["dp_bits"], "arms": rows,
                                     "slope_log_ratio_vs_log_r_plus_1": slope})
    verdict_cheaper = [(i["instance"], a["r"]) for i in summary["instances"] for a in i["arms"]
                       if a["r"] and a["cheaper_than_r0"]]
    within = all(0.7 <= a["ratio_over_sqrt_r_plus_1"] <= 1.3 for i in summary["instances"]
                 for a in i["arms"] if a["r"])
    summary["H_L3_survives"] = any(all(a["cheaper_than_r0"] for i in summary["instances"]
                                       for a in i["arms"] if a["r"] == r) for r in res["arms_r"][1:])
    summary["arms_cheaper_than_rho"] = verdict_cheaper
    summary["prediction_sqrt_within_30pct"] = within
    (HERE / "summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    for i in summary["instances"]:
        print(f"{i['instance']} q={i['q']} slope={i['slope_log_ratio_vs_log_r_plus_1']:.3f}")
        for a in i["arms"]:
            print(f"   r={a['r']:2d} S={a['mean_S']:6.2f} ratio={a['ratio_geomean']:5.2f} "
                  f"[{a['ratio_ci95'][0]:.2f}, {a['ratio_ci95'][1]:.2f}] /sqrt(r+1)={a['ratio_over_sqrt_r_plus_1']:.2f}")
    print("H-L3 survives:", summary["H_L3_survives"], " prediction within ±30%:", within)
    try:
        plot(summary)
    except ImportError as e:
        print("no plot:", e, file=sys.stderr)


def plot(summary):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    rs = [0, 1, 3, 7, 15, 31]
    ax.plot([r + 1 for r in rs], [math.sqrt(r + 1) for r in rs], color="#888888", ls="--", lw=1,
            label=r"$\sqrt{r+1}$ (birthday bound)")
    colors = ["#2a6f97", "#c44536", "#4d9078", "#8e6c8a"]
    for col, inst in zip(colors, summary["instances"]):
        x = [a["r"] + 1 for a in inst["arms"]]
        y = [a["ratio_geomean"] for a in inst["arms"]]
        lo = [a["ratio_geomean"] - a["ratio_ci95"][0] for a in inst["arms"]]
        hi = [a["ratio_ci95"][1] - a["ratio_geomean"] for a in inst["arms"]]
        ax.errorbar(x, y, yerr=[lo, hi], marker="o", ms=4, lw=1.2, capsize=2, color=col,
                    label=f"q ≈ 2^{math.log2(inst['q']):.1f}")
    ax.set_xscale("log", base=2)
    ax.set_yscale("log", base=2)
    ax.set_xlabel("r + 1 (unknown-log steps + 1)")
    ax.set_ylabel("counted group ops / plain rho (r = 0), paired")
    ax.set_title("L3: rho that harvests factor-base relations")
    ax.axhline(1.0, color="black", lw=0.6)
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    out = HERE / "figures"
    out.mkdir(exist_ok=True)
    for ext in ("svg", "png", "pdf"):
        fig.savefig(out / f"l3_ratio.{ext}", dpi=(72 if ext == "png" else 150))


if __name__ == "__main__":
    main()
