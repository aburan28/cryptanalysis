"""Render recorded beam hit counts and the frozen architecture as report assets."""
from pathlib import Path
import csv
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).parent
for stem, folder, title in [
    ("summary.csv", "reports/run-20261222T1036Z", "Initial run: invalid comparison"),
    ("corrected_summary.csv", "reports/run-20261222T1044Z", "Corrected shared pair completion"),
]:
    rows = list(csv.DictReader((ROOT / stem).open()))
    rungs = sorted({int(row["r"]) for row in rows})
    series = [("score", 1, "Score, width 1", "#126c8a"),
              ("control", 1, "SHA, width 1", "#78b6c8"),
              ("score", None, "Score, width N", "#b35c34"),
              ("control", None, "SHA, width N", "#dfaa7a")]
    x = np.arange(len(rungs))
    fig, ax = plt.subplots(figsize=(10, 4.9))
    for index, (arm, width, label, color) in enumerate(series):
        values = []
        for r in rungs:
            row = next(row for row in rows if int(row["r"]) == r and row["arm"] == arm
                       and (int(row["width"]) == width if width else int(row["width"]) == int(row["n"])))
            values.append(int(row["hits"]))
        bars = ax.bar(x + (index - 1.5) * 0.19, values, width=0.18, label=label, color=color)
        ax.bar_label(bars, padding=2, fontsize=7, rotation=90)
    ax.set_xticks(x, [f"r={r:,}" for r in rungs])
    ax.set_ylabel("Verified full-point six-summand hits / 4,096 sources")
    ax.set_title(title)
    ax.legend(ncol=2, fontsize=8, loc="upper right")
    ax.set_ylim(0, max(380, ax.get_ylim()[1] * 1.08))
    ax.grid(axis="y", alpha=0.18)
    ax.set_axisbelow(True)
    fig.tight_layout()
    out = ROOT / folder / "hits"
    fig.savefig(out.with_suffix(".svg"))
    fig.savefig(out.with_suffix(".png"), dpi=150)
    plt.close(fig)

svg = '''<svg xmlns="http://www.w3.org/2000/svg" width="1100" height="270" viewBox="0 0 1100 270">
<style>text{font-family:Arial,sans-serif;fill:#173044} .h{font-size:19px;font-weight:bold}.s{font-size:14px}.box{fill:#edf5f7;stroke:#126c8a;stroke-width:2}.shared{fill:#fff0e6;stroke:#b35c34;stroke-width:2}</style>
<rect width="1100" height="270" fill="white"/><text x="22" y="32" class="h">Corrected six-summand component: both arms share exact pair completion</text>
<rect x="24" y="72" width="205" height="90" rx="12" class="box"/><text x="44" y="106" class="h">Natural source</text><text x="44" y="135" class="s">S = Q + [u]G, Q coordinates</text>
<path d="M229 117 H270" stroke="#173044" stroke-width="3" marker-end="url(#a)"/>
<rect x="270" y="72" width="195" height="90" rx="12" class="box"/><text x="288" y="106" class="h">Beam depths 1-3</text><text x="288" y="135" class="s">score or SHA; width 1 / N</text>
<path d="M465 117 H505" stroke="#173044" stroke-width="3" marker-end="url(#a)"/>
<rect x="505" y="72" width="240" height="90" rx="12" class="shared"/><text x="523" y="105" class="h">Depth-4 lookup</text><text x="523" y="134" class="s">all retained 3-set children</text>
<path d="M745 117 H785" stroke="#173044" stroke-width="3" marker-end="url(#a)"/>
<rect x="785" y="72" width="286" height="90" rx="12" class="shared"/><text x="802" y="105" class="h">Shared pair multimap</text><text x="802" y="134" class="s">all B_i+B_j, i&lt;j; verify 6 points</text>
<text x="24" y="210" class="s">Cold cost charges base/target/source construction, every rejected draw, pair-table build, every group addition and inversion, SHA/comparisons, verification and memory.</text>
<text x="24" y="237" class="s">Width N enumerates all C(N,2) second-layer pairs per source. One useful row per hit is an optimistic assumption; rank and target logs were not measured.</text>
<defs><marker id="a" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="8" markerHeight="8" orient="auto-start-reverse"><path d="M0 0 L10 5 L0 10 Z" fill="#173044"/></marker></defs></svg>'''
(ROOT / "architecture.svg").write_text(svg)
