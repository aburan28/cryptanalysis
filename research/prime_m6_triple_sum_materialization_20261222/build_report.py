"""Render the measured component chart and a compact visual PDF report."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from reportlab.lib import colors
from reportlab.lib.styles import getSampleStyleSheet
from reportlab.lib.units import inch
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Image, Table, TableStyle, PageBreak

HERE = Path(__file__).resolve().parent
with (HERE / "raw.csv").open(newline="") as f:
    rows = list(csv.DictReader(f))

fig, ax = plt.subplots(figsize=(8.5, 5.0), layout="constrained")
for arm, color, marker in (("flat", "#12677a", "o"), ("progression", "#bb6334", "s")):
    subset = [row for row in rows if row["arm"] == arm]
    ax.plot([int(x["r"]) for x in subset],
            [float(x["expected_query_fp_for_nplus1"]) for x in subset],
            marker=marker, color=color, linewidth=2, label=arm + " base")
ax.set(xscale="log", yscale="log", xlabel="Prime subgroup order r",
       ylabel="Expected full-scan query Fp operations for N+1 rows",
       title="Explicit triple-sum table: yield-adjusted query cost")
ax.grid(True, which="both", alpha=0.2)
ax.legend()
fig.savefig(HERE / "cost_vs_yield.svg")
fig.savefig(HERE / "cost_vs_yield.png", dpi=190)
plt.close(fig)

styles = getSampleStyleSheet()
pdf = SimpleDocTemplate(str(HERE / "REPORT.pdf"), pagesize=(612, 792),
                        rightMargin=45, leftMargin=45, topMargin=45, bottomMargin=45)
story = [
    Paragraph("Deduplicated triple-sum materialization", styles["Title"]),
    Paragraph("Scoped negative result | 2026-12-22 UTC | [pcc:unverified]", styles["Normal"]),
    Spacer(1, 12),
    Paragraph("Mechanism and exact lower bound", styles["Heading2"]),
    Paragraph("Materialize every distinct full-point sum of three distinct factor-base labels, retaining all three-label masks. A uniform source point R gives one useful six-distinct row only when R belongs to six-sum support S6. Since S6 is contained in A3+A3, |A3| squared is at least r times p_rel. With q=N+1 required rows, explicit table storage plus source trials costs at least max(sqrt(r p_rel), q/p_rel), which is at least (r q)^(1/3). At N of order r^(1/6), this is Omega(r^(7/18)) word operations. A full scan needs Omega(r^(2/3)) complement tests. These bounds apply only to the one-row materialized-table interface. [pcc:unverified]", styles["BodyText"]),
    Spacer(1, 10),
    Paragraph("Exact component panel", styles["Heading2"]),
]
data = [["r", "N", "base", "|A3|", "|S6|", "p_rel", "expected query Fp"]]
for x in rows:
    data.append([x["r"], x["n_base"], x["arm"], x["distinct_triple_sums"],
                 x["six_support"], f'{float(x["p_rel"]):.6f}',
                 f'{float(x["expected_query_fp_for_nplus1"]):,.0f}'])
t = Table(data, colWidths=[57, 26, 70, 45, 50, 61, 130])
t.setStyle(TableStyle([("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#dcebf0")),
                      ("GRID", (0, 0), (-1, -1), 0.3, colors.lightgrey),
                      ("FONTSIZE", (0, 0), (-1, -1), 8), ("BOTTOMPADDING", (0, 0), (-1, -1), 4)]))
story.extend([t, PageBreak(), Paragraph("Yield-adjusted component cost", styles["Heading2"]),
              Image(str(HERE / "cost_vs_yield.png"), width=500, height=294),
              Spacer(1, 10),
              Paragraph("Independent replay matched all eight supports and all 256 coordinate-only target membership flags. Progression is a known-log structural control. Neither arm solves held-out discrete logs, so the chart is not an attack-to-rho comparison. The generic progression table builder is not a specialized baseline. Full cost columns, the exact proof, limitations, sources and graph check are in REPORT.md; frozen inputs are in PROTOCOL.md and PANEL.json. [pcc:unverified]", styles["BodyText"]),
              Spacer(1, 9),
              Paragraph('<link href="https://github.com/isogeny-labs/workspace/pull/354">Conditional six-summand oracle: workspace PR #354</link>', styles["Normal"])])
pdf.build(story)
print("Rendered cost_vs_yield.svg, cost_vs_yield.png, REPORT.pdf")
