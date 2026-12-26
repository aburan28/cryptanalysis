#!/usr/bin/env python3
"""Render the proposal map. The labels are editorial, not measurements."""

from pathlib import Path
from datetime import datetime, timezone

import matplotlib

matplotlib.use("Agg")
matplotlib.rcParams["svg.fonttype"] = "none"
matplotlib.rcParams["svg.hashsalt"] = "genus-2-9-index-calculus-leads-20261217"
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch


OUT = Path(__file__).resolve().parent

rows = [
    ("2", "Kummer prefilter", "Degree-2 LP pool", "Involution rank"),
    ("3", "Quartic line batch", "Hyperelliptic 2LP", "Picard orbit rank"),
    ("4", "Split-quadric ruling", "Two-node quintic", "Mixed-degree base"),
    ("5", "One-node quintic", "Trigonal schedule", "LP cap by rank"),
    ("6", "Smooth quintic", "Cubic-cover degree", "Cubic orbit fold"),
    ("7", "Three-node sextic", "Cubic-cover ℓ=2/3", "Degree-3 LA"),
    ("8", "Two-node sextic", "Staged smoothness", "p-Frobenius orbit"),
    ("9", "One-node sextic", "Cubic-cover ℓ=3", "Cutoff calibration"),
]

colors = [
    ("#e7f0fa", "#356a9a"),
    ("#e9f4e8", "#3c7a4d"),
    ("#fff0dc", "#a66e2c"),
]
headers = ["Model geometry (M)", "Relation collection (R)", "Rank / cold cost (C)"]
xpos = [0.65, 3.75, 6.85]
width = 2.8

fig, ax = plt.subplots(figsize=(10.2, 7.4))
fig.patch.set_facecolor("white")
ax.set_xlim(0, 10.2)
ax.set_ylim(0, 9.5)
ax.axis("off")

ax.text(
    5.1, 9.25, "24 proposed index-calculus screens · genera 2–9",
    ha="center", va="center", fontsize=15, fontweight="bold", color="#22313f"
)
ax.text(
    5.1, 8.88, "Each box is untested; model eligibility and signed relation replay come first.",
    ha="center", va="center", fontsize=9, color="#465667"
)

for j, title in enumerate(headers):
    x = xpos[j]
    ax.text(x + width / 2, 8.43, title, ha="center", va="center",
            fontsize=11, fontweight="bold", color=colors[j][1])

for j in (0, 1):
    ax.add_patch(FancyArrowPatch(
        (xpos[j] + width + 0.04, 8.43),
        (xpos[j + 1] - 0.09, 8.43),
        arrowstyle="->", mutation_scale=12, linewidth=1.1, color="#526372"
    ))

for i, (genus, *labels) in enumerate(rows):
    y = 7.62 - i * 0.91
    ax.text(0.29, y + 0.36, f"g={genus}", ha="center", va="center",
            fontsize=10.5, fontweight="bold", color="#243746")
    for j, label in enumerate(labels):
        face, edge = colors[j]
        box = FancyBboxPatch(
            (xpos[j], y), width, 0.7,
            boxstyle="round,pad=0.035,rounding_size=0.085",
            linewidth=1.0, edgecolor=edge, facecolor=face
        )
        ax.add_patch(box)
        ax.text(
            xpos[j] + 0.13, y + 0.48, f"G{genus}-{('M', 'R', 'C')[j]}",
            ha="left", va="center", fontsize=9.3, fontweight="bold", color=edge
        )
        ax.text(
            xpos[j] + 0.13, y + 0.2, label,
            ha="left", va="center", fontsize=9.7, color="#1d2d38"
        )

ax.text(
    5.1, 0.24, "Read each lead card for its conditions, first falsifying test, and defensive use.",
    ha="center", va="center", fontsize=9, color="#465667"
)

fig.savefig(
    OUT / "lead-map.svg", bbox_inches="tight", pad_inches=0.13,
    metadata={"Date": "2026-12-17"}
)
fig.savefig(
    OUT / "lead-map.pdf", bbox_inches="tight", pad_inches=0.13,
    metadata={"CreationDate": datetime(2026, 12, 17, tzinfo=timezone.utc)}
)
plt.close(fig)

svg = OUT / "lead-map.svg"
svg.write_text(
    "\n".join(line.rstrip() for line in svg.read_text().splitlines()) + "\n"
)
