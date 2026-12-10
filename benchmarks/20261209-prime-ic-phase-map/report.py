#!/usr/bin/env python3
"""One-page PDF for the prime-IC wall phase map. Run with a matplotlib python."""
import json
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

DATA = sys.argv[1] if len(sys.argv) > 1 else "data/phase_breakdown.json"
OUT = sys.argv[2] if len(sys.argv) > 2 else "report.pdf"
res = json.load(open(DATA))

configs = list(res.keys())
phases = ["factor_base_ns", "setup_ns", "walk_ns", "linalg_ns"]
colors = {"factor_base_ns": "#718096", "setup_ns": "#2b6cb0",
          "walk_ns": "#c05621", "linalg_ns": "#38a169"}

with PdfPages(OUT) as pdf:
    fig = plt.figure(figsize=(8.27, 11.69))
    fig.suptitle("Prime-field IC pipeline — wall-time phase map", fontsize=13,
                 y=0.985)

    ax0 = fig.add_axes([0.08, 0.74, 0.86, 0.17])
    ax0.axis("off")
    ax0.text(0.0, 1.0,
             "secp256k1 analogue, seed 20260922, median of samples.\n"
             "subtract = walk-bound (~99%) but is the honest O(|F|) baseline "
             "whose counted\ngroup-ops ARE its cost model -> not pure-speed-able "
             "without breaking the fingerprint.\n"
             "mitm = setup-bound (~88%); iteration 1 showed the setup build is "
             "near-optimal.\n"
             "No safe pure-speed headroom at these scales; engine unchanged.",
             va="top", ha="left", fontsize=9, family="monospace")

    # Stacked horizontal bars of phase wall per config (ms).
    ax1 = fig.add_axes([0.26, 0.40, 0.68, 0.28])
    y = range(len(configs))
    left = [0.0] * len(configs)
    for ph in phases:
        vals = [res[c]["median_ns"][ph] / 1e6 for c in configs]
        ax1.barh(list(y), vals, left=left, color=colors[ph],
                 label=ph.replace("_ns", ""))
        left = [l + v for l, v in zip(left, vals)]
    ax1.set_yticks(list(y))
    ax1.set_yticklabels(configs, fontsize=8)
    ax1.set_xlabel("wall time (ms, median)")
    ax1.set_title("Phase wall per config (log x)", fontsize=10)
    ax1.set_xscale("log")
    ax1.legend(fontsize=8, loc="lower right")
    ax1.grid(True, axis="x", which="both", alpha=0.3)

    # Dominant-phase share table.
    ax2 = fig.add_axes([0.08, 0.08, 0.86, 0.24])
    ax2.axis("off")
    rows = [["config", "total ms", "dominant", "share"]]
    for c in configs:
        m = res[c]["median_ns"]
        tot = m["total_wall_ns"]
        dom = max(phases, key=lambda p: m[p])
        rows.append([c, f"{tot/1e6:.2f}", dom.replace("_ns", ""),
                     f"{100*m[dom]/tot:.0f}%"])
    tbl = ax2.table(cellText=rows, loc="center", cellLoc="left")
    tbl.auto_set_font_size(False)
    tbl.set_fontsize(8)
    tbl.scale(1, 1.4)
    pdf.savefig(fig)
    plt.close(fig)
print("wrote", OUT)
