#!/usr/bin/env python3
"""Plot the recorded values of the elliptic-net performance run.
Plots only what the runners recorded (and the fits analyze.py computed);
it runs nothing and recomputes no measurement."""
import json, math, os
import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["svg.fonttype"] = "none"
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
m = json.load(open(os.path.join(HERE, "..", "metrics.json"), encoding="utf-8"))
m32 = json.load(open(os.path.join(HERE, "..", "metrics_rho32.json"), encoding="utf-8"))
cells = [c for c in m["cells"] if c["path"] == ["sphere"]]
rho = m32["arm_r"]["instances"]
C = {"fp": "#4C72B0", "koblitz": "#DD8452", "rho": "#55A868"}


def save_png(fig, path):
    """PNG render for the PDF and for reading in-session, quantised to 256
    colours so the committed figure stays under the 64 KB limit."""
    from PIL import Image
    fig.savefig(path, dpi=100)
    im = Image.open(path).convert("RGB").quantize(colors=256, method=Image.MEDIANCUT)
    im.save(path, optimize=True)

# ── figure 1: wall time against group order, both arms ──────────────────────
fig, ax = plt.subplots(figsize=(9.2, 5.6))
for fam, mark in (("fp", "o"), ("koblitz", "s")):
    xs = [c["order"] for c in cells if c["family"] == fam]
    ys = [c["p2_wall_s"] for c in cells if c["family"] == fam]
    ax.scatter(xs, ys, c=C[fam], marker=mark, s=46, edgecolor="black", linewidth=0.4,
               label=f"elliptic-net sphere search, {fam} ({len(xs)} cells)", zorder=3)
    f = m["families"][fam]["m4_e_W"]
    if f:
        gx = [min(xs), max(xs)]
        ax.plot(gx, [2 ** (f["intercept"] + f["slope"] * math.log2(x)) for x in gx],
                c=C[fam], lw=1.1, ls="--", zorder=2,
                label=f"   fit: wall ∝ N^{{{f['slope']:.2f}±{f['slope_se']:.2f}}}, R²={f['r2']:.2f}")
xs = [i["r"] for i in rho]
ys = [i["negation"]["mean_wall_ms"] / 1000.0 for i in rho]
ax.scatter(xs, ys, c=C["rho"], marker="^", s=52, edgecolor="black", linewidth=0.4, zorder=3,
           label="matched rho, negation walk (A=2), 32 runs")
fits = {(f["regime"], f["walk"]): f for f in m32["arm_r"]["fits"]}
ax.annotate("same curve, same order (r = 65,587):\n110.9 s  vs  0.035 ms  →  3.1 × 10⁶ ×",
            xy=(65587, 0.06), xytext=(620, 4e-3), fontsize=9,
            arrowprops=dict(arrowstyle="->", lw=1.0, color="#333"))
ax.annotate("", xy=(65587, 0.035e-3), xytext=(65587, 110.9),
            arrowprops=dict(arrowstyle="<->", lw=1.0, color="#777", ls=":"))
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlabel("group order N (subgroup the instrument solved in)")
ax.set_ylabel("wall-clock seconds for one complete solve")
ax.set_title("What the elliptic-net implementation costs, against the matched rho reference\n"
             "one container, 4 CPUs; arm A = zhang_sphere_sum brute-force sphere search; "
             "arm R = ca-ic rho negation walk", fontsize=10)
ax.grid(alpha=0.3, which="both", lw=0.4)
ax.legend(fontsize=8, loc="upper left")
fig.tight_layout()
fig.savefig(os.path.join(HERE, "cost_vs_order.svg"))
save_png(fig, os.path.join(HERE, "cost_vs_order.png"))

# ── figure 2: per-unit costs and the EDS arm ────────────────────────────────
fig2, (a1, a2) = plt.subplots(1, 2, figsize=(11.2, 4.6))
for fam, mark in (("fp", "o"), ("koblitz", "s")):
    xs = [c["bits"] for c in cells if c["family"] == fam]
    ys = [c["us_per_p1_omega"] for c in cells if c["family"] == fam]
    a1.scatter(xs, ys, c=C[fam], marker=mark, s=46, edgecolor="black", linewidth=0.4, label=fam, zorder=3)
    f = m["families"][fam]["m1_fit_vs_bits"]
    if f:
        gx = [min(xs), max(xs)]
        a1.plot(gx, [2 ** (f["intercept"] + f["slope"] * math.log2(x)) for x in gx], c=C[fam], lw=1.1, ls="--",
                label=f"   ∝ bits^{{{f['slope']:.2f}±{f['slope_se']:.2f}}}")
a1.set_xscale("log"); a1.set_yscale("log")
a1.set_xlabel("field size (bits)"); a1.set_ylabel("µs per support weight Ω(v)")
a1.set_title("M1: cost of one elliptic-net weight", fontsize=10)
a1.grid(alpha=0.3, which="both", lw=0.4); a1.legend(fontsize=8)

b = m["arm_b"]
ps = sorted({c["p"] for c in b["cells"]})
med = lambda p, k: sorted(c[k] for c in b["cells"] if c["p"] == p)[1]
a2.plot(ps, [med(p, "analyze_s") for p in ps], "o-", c="#C44E52", lw=1.2, ms=5,
        label=f"eds_residue::analyze()  ∝ p^{{{b['analyze_fit_vs_p']['slope']:.2f}±{b['analyze_fit_vs_p']['slope_se']:.2f}}}")
a2.plot(ps, [med(p, "eds_sequence_s") for p in ps], "s-", c="#8172B3", lw=1.2, ms=5,
        label=f"eds_sequence(), {b['ns_per_eds_term']['median']:.0f} ns per term")
a2.set_xscale("log"); a2.set_yscale("log")
a2.set_xlabel("prime p"); a2.set_ylabel("wall-clock seconds (median of 3)")
a2.set_title("M6: the structural EDS instrument", fontsize=10)
a2.grid(alpha=0.3, which="both", lw=0.4); a2.legend(fontsize=8, loc="upper left")
fig2.suptitle("Per-unit costs of the elliptic-net code, run 20261216T2238Z-elliptic-net-perf  [pcc:unverified]", fontsize=10)
fig2.tight_layout(rect=(0, 0, 1, 0.94))
fig2.savefig(os.path.join(HERE, "per_unit_costs.svg"))
save_png(fig2, os.path.join(HERE, "per_unit_costs.png"))
print("wrote cost_vs_order.svg/.png and per_unit_costs.svg/.png")
