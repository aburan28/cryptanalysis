"""Render the exact component chart and a compact visual PDF report."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from reportlab.lib import colors
from reportlab.lib.styles import getSampleStyleSheet
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Image, Table, TableStyle, PageBreak

HERE = Path(__file__).resolve().parent
with (HERE / "raw.csv").open(newline="") as f:
    rows = list(csv.DictReader(f))

fig, (ax_cost, ax_rows) = plt.subplots(1, 2, figsize=(10, 4.2), layout="constrained")
for arm, color, marker in (("coset", "#12677a", "o"), ("flat", "#bb6334", "s")):
    subset = [x for x in rows if x["arm"] == arm]
    ax_cost.plot([int(x["r"]) for x in subset],
                 [float(x["expected_query_fp_rank_weighted"]) for x in subset],
                 color=color, marker=marker, linewidth=2, label=arm)
ax_cost.set(xscale="log", yscale="log", xlabel="Prime subgroup order r",
            ylabel="Rank-weighted expected query Fp operations",
            title="Full-scan component cost")
ax_cost.grid(True, which="both", alpha=0.2)
ax_cost.legend()
coset = [x for x in rows if x["arm"] == "coset"]
ax_rows.plot([int(x["r"]) for x in coset],
             [int(x["max_raw_rows_per_source"]) for x in coset],
             color="#bb6334", marker="s", linewidth=2, label="raw decompositions")
ax_rows.plot([int(x["r"]) for x in coset],
             [int(x["max_canonical_rows_per_source"]) for x in coset],
             color="#12677a", marker="o", linewidth=2, label="canonical equations")
ax_rows.set(xscale="log", yscale="log", xlabel="Prime subgroup order r",
            ylabel="Maximum rows at one source",
            title="Raw multiplicity collapses")
ax_rows.set_ylim(0.8, 400)
ax_rows.grid(True, which="both", alpha=0.2)
ax_rows.legend(fontsize=8)
fig.savefig(HERE / "cost_and_rows.svg")
fig.savefig(HERE / "cost_and_rows.png", dpi=190)
plt.close(fig)

styles = getSampleStyleSheet()
pdf = SimpleDocTemplate(str(HERE / "REPORT.pdf"), pagesize=(612, 792),
                        rightMargin=43, leftMargin=43, topMargin=43, bottomMargin=43)
story = [
    Paragraph("Translated seed-coset six-summand gate", styles["Title"]),
    Paragraph("Scoped collision-free mechanism negative | 2026-12-22 UTC | [pcc:unverified]", styles["Normal"]),
    Spacer(1, 11),
    Paragraph("Canonical equations", styles["Heading2"]),
    Paragraph("A factor-base label has form H_j + [i]G. Six distinct labels produce a seed-count vector n and public offset sum k. Several raw subsets with the same (n,k) yield one source point and one normalized equation. Exact toy censuses found up to 230 raw decompositions at one source, yet every coset source had one canonical equation and rank one. The flat control uses different columns. [pcc:unverified]", styles["BodyText"]),
    Spacer(1, 7),
    Paragraph("Conditional cold-cost floor", styles["Heading2"]),
    Paragraph("In the collision-free formal model, triple support is Theta(H^3 L) and six-word support is Theta(H^6 L), for N=HL=Theta(r^(1/6)). With L=N^lambda, a full materialized table plus one target descent has best possible exponent 5/14 at lambda=3/7. Requiring H+1 independent rows gives exponent 7/18 at lambda=1/3. Both exceed one third. These bounds assume injective signatures and are not general ECDLP lower bounds. [pcc:unverified]", styles["BodyText"]),
    Spacer(1, 9),
    Paragraph("Exact component panel", styles["Heading2"]),
]
data = [["r", "H×L", "arm", "|A3|", "|S6|", "max raw", "max canon.", "query Fp"]]
for x in rows:
    data.append([x["r"], f'{x["h"]}×{x["l"]}', x["arm"],
                 x["triple_support"], x["six_support"],
                 x["max_raw_rows_per_source"], x["max_canonical_rows_per_source"],
                 f'{float(x["expected_query_fp_rank_weighted"]):,.0f}'])
table = Table(data, colWidths=[52, 37, 48, 42, 48, 63, 64, 100])
table.setStyle(TableStyle([("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#dcebf0")),
                           ("GRID", (0, 0), (-1, -1), 0.3, colors.lightgrey),
                           ("FONTSIZE", (0, 0), (-1, -1), 8),
                           ("BOTTOMPADDING", (0, 0), (-1, -1), 4)]))
story.extend([table, PageBreak(),
              Paragraph("Measured component costs and row identity", styles["Heading2"]),
              Image(str(HERE / "cost_and_rows.png"), width=520, height=218),
              Spacer(1, 12),
              Paragraph("The two curves are component diagnostics from four reused toy sizes. The query-cost axis counts Fp M/S/A, with inversions charged through their exponentiation. No held-out DLP was solved, and the chart is not a rho comparison or exponent fit. A separate Rust affine-law replay matches the eight support/class/rank rows and checks 256 coordinate-only target membership flags. The full accounting and source links are in REPORT.md; exact inputs are in PANEL.json and PROTOCOL.md. [pcc:unverified]", styles["BodyText"]),
              Spacer(1, 9),
              Paragraph('<link href="https://github.com/isogeny-labs/workspace/pull/354">Conditional six-summand oracle: workspace PR #354</link>', styles["Normal"])])
pdf.build(story)
print("Rendered cost_and_rows.svg, cost_and_rows.png, REPORT.pdf")
