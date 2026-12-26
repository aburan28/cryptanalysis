"""Render only the values retained in the frozen raw JSONL; no measurement here."""
import json
from pathlib import Path

import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[4]
RAW = ROOT / "experiments/prime-m6-coordinate-prefix-20261221/raw.jsonl"
HERE = Path(__file__).resolve().parent
rows = [json.loads(line) for line in RAW.read_text().splitlines()]
assert len(rows) == 3

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9,
                     "svg.hashsalt": "prime-m6-coordinate-prefix-20261221/v1"})
fig, axes = plt.subplots(1, 2, figsize=(9.1, 3.65))
palette = {"prefix": "#175b9a", "random": "#c05b21"}
for name in ("prefix", "random"):
    r = [row["r"] for row in rows]
    hit = [row["arms"][name]["exact_p_rel"] for row in rows]
    work = [row["arms"][name]["optimistic_cold_B_row_M_plus_S"] for row in rows]
    axes[0].plot(r, hit, marker="o", lw=2, label=name, color=palette[name])
    axes[1].plot(r, work, marker="o", lw=2, label=name, color=palette[name])
for ax in axes:
    ax.set_xscale("log")
    ax.grid(alpha=.23)
    ax.set_xlabel("subgroup order r (3 toy curves)")
axes[0].set_ylabel("exact ideal uniform-blind hit probability D/r")
axes[1].set_ylabel("optimistic cold B-row cost (Fp M+S)")
axes[1].set_yscale("log")
axes[0].legend(frameon=False)
fig.suptitle("Coordinate x-bucket vs same-length random thinning", weight="bold")
fig.subplots_adjust(left=.09, right=.98, bottom=.23, top=.84, wspace=.23)
fig.text(.5, .055, "Run 20261221T2036Z · 32 coordinate-only targets × 64 public blinds/cell · no fitted CI",
         ha="center", fontsize=8)
fig.savefig(HERE / "graph.svg", bbox_inches="tight", metadata={"Date": None})
fig.savefig(HERE / "graph.png", dpi=150, bbox_inches="tight")
svg = HERE / "graph.svg"
svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines()) + "\n")
