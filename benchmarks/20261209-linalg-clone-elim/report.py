#!/usr/bin/env python3
import sys, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
OUT=sys.argv[1] if len(sys.argv)>1 else "report.pdf"
cfgs=["mitm size256","subtract size128","mitm size512"]; ratios=[0.996,0.998,1.013]
with PdfPages(OUT) as pdf:
    fig=plt.figure(figsize=(8.27,11.69)); fig.suptitle("Incremental-Gauss LA: per-row clone elimination",fontsize=13,y=0.98)
    ax0=fig.add_axes([0.08,0.72,0.86,0.2]); ax0.axis("off")
    ax0.text(0.0,1.0,"Remove two per-row clones in add_row (pivot reduction -> borrow;\nback-substitution -> mem::take). Strictly fewer allocations.\n\nCorrectness: row_ops/nonzeros/rank byte-identical (fp 34e44f9b61d5778f;\nrow_ops 18556 at size512), verified true, linalg tests 6/6.\n\nWall: NEUTRAL at measurable toy scales (within noise). Large-matrix\nregime where it pays off is beyond <=20-bit analogues. Landed as an\nallocation reduction, not a measured speed win.",va="top",ha="left",fontsize=9,family="monospace")
    ax1=fig.add_axes([0.14,0.4,0.76,0.26]); ax1.bar(cfgs,ratios,color="#2b6cb0"); ax1.axhline(1.0,color="#c05621",ls="--")
    ax1.set_ylabel("LA wall ratio tuned/baseline (median)"); ax1.set_ylim(0.9,1.1); ax1.set_title("Neutral across sizes (1.0 = no change)",fontsize=10)
    for i,r in enumerate(ratios): ax1.annotate(f"{r:.3f}",(i,r),ha="center",va="bottom",fontsize=8)
    pdf.savefig(fig); plt.close(fig)
print("wrote",OUT)
