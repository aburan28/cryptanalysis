#!/usr/bin/env python3
"""Render the cross-math lead map: leads -> barriers attacked -> merge targets.

The labels are editorial, not measurements. House-lane leads L1-L8 (2026-12-20);
extended with Mythos leads if any survive deduplication.
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
matplotlib.rcParams["svg.fonttype"] = "none"
matplotlib.rcParams["svg.hashsalt"] = "crossmath-leadmix-20261220"
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

OUT = Path(__file__).resolve().parent

# (lead, fields mixed, barrier, merges/subsumes)
rows = [
    ("L1 Quenched census", "stat.mech x add.comb x LD",
     "factor-base yield", "bounds F1/C4/tilt predictors"),
    ("L2 Staircase slope", "tropical geo x comm.alt x LP",
     "slope barrier", "subsumes SA/MILP; presentation corollaries"),
    ("L3 Stride calculus", "spectral graph x Z/r rep th x struct LA",
     "LA cost / stuck phase", "subsumes SUBEXP-3/C4"),
    ("L4 Diffusive schedule", "noneq stat.mech x Markov x stopping",
     "setup cost (scheduler)", "merges L3, SUBEXP-3"),
    ("L5 Cubic inverse", "higher-order Fourier x arith.geom",
     "relation source (U3)", "subsumes 6a9a3d; merges MOON-8"),
    ("L6 Orbit propagator", "equivariant ML x rep th x CDCL",
     "setup / PDP degree", "subsumes C5/MOON-2"),
    ("L7 Volcano router", "isogeny volcanoes x graph algo x ecdb",
     "target-descent cost", "merges 2 live eng. leads"),
    ("L8 Tropical theta", "tropical geo x AG theta x LP",
     "ISO1 setup + endpoint", "genus-four endpoint obligation"),
    ("M1 Sidon ceiling", "add.comb x l-adic sheaves x GL",
     "yield (proved ceiling 1.58)", "subsumes 6a9a3d/MOON-8/torsor"),
    ("M2 Split audit", "formal groups x CFT x EDLS",
     "setup (p-adic lanes)", "closes EDS/Coleman/E^nat lanes"),
    ("M3 Epsilon-parity", "root numbers x Sel2/Sha x GL",
     "hardcore-bit audit", "subsumes d9715b/d448ce"),
    ("M4 Pencil nogo", "Shioda-Tate x heights x generic LB",
     "relation source (xedni)", "subsumes xedni lanes + CH-L4"),
    ("M5 Molien slope", "invariant th x comm.alt x monodromy",
     "slope barrier (symmetry)", "subsumes 5 lanes to constant"),
    ("M6 Pseudo-slope", "proof complexity x comm.alt x AN",
     "slope barrier (proof cplx)", "only L-exponent route; subsumes SA/CDCL lanes"),
]

fig, ax = plt.subplots(figsize=(13.5, 9.6))
ax.set_xlim(0, 13.5)
ax.set_ylim(0, 9.6)
ax.axis("off")

col_x = (0.3, 4.6, 8.0, 11.1)
col_w = (3.9, 3.1, 2.8, 2.2)
headers = ("lead (house lane)", "fields mixed", "barrier attacked", "merge / subsume")
for x, w, h in zip(col_x, col_w, headers):
    ax.text(x + w / 2, 9.25, h, ha="center", va="center", fontsize=10,
            fontweight="bold")

y0, dy = 8.75, 0.62
for i, (lead, fields, barrier, merge) in enumerate(rows):
    y = y0 - i * dy
    for x, w, txt, fs in ((col_x[0], col_w[0], lead, 8.5),
                          (col_x[1], col_w[1], fields, 7.5),
                          (col_x[2], col_w[2], barrier, 7.5),
                          (col_x[3], col_w[3], merge, 7.5)):
        box = FancyBboxPatch((x, y - 0.22), w, 0.44,
                             boxstyle="round,pad=0.02,rounding_size=0.06",
                             linewidth=0.7, edgecolor="#555",
                             facecolor="#f4f6fa" if i % 2 == 0 else "#ffffff")
        ax.add_patch(box)
        ax.text(x + w / 2, y, txt, ha="center", va="center", fontsize=fs)
    for a, b in ((0, 1), (1, 2), (2, 3)):
        x1 = col_x[a] + col_w[a] + 0.04
        x2 = col_x[b] - 0.04
        ax.add_patch(FancyArrowPatch((x1, y), (x2, y),
                                     arrowstyle="-|>", mutation_scale=9,
                                     linewidth=0.8, color="#888"))

ax.text(6.75, 0.22,
        "crossmath-leadmix-20261220 — house-lane L1-L8 + Mythos 5.1 M1-M6 (bounded retry; 5.2 refused, "
        "Astra 6.3/6.2 refused on every framing). Editorial map; no measurements.",
        ha="center", fontsize=7.2, color="#444")

fig.savefig(OUT / "lead-map.svg", format="svg", bbox_inches="tight")
fig.savefig(OUT / "lead-map.png", format="png", dpi=160, bbox_inches="tight")
print("wrote", OUT / "lead-map.svg", "and lead-map.png")