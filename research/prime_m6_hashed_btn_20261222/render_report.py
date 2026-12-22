#!/usr/bin/env python3
"""Render final toy-only cost screen from frozen derived metrics."""

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from reportlab.lib.pagesizes import letter
from reportlab.pdfgen import canvas

ROOT = Path(__file__).resolve().parent
development = json.loads((ROOT / "metrics-development.json").read_text())["fields"]
holdout = json.loads((ROOT / "metrics-holdout.json").read_text())["fields"]
fields = development + holdout
best = [min(r["cold_over_rho"] for r in f["replicates"]
            if r["cold_over_rho"] is not None) for f in fields]

fig, ax = plt.subplots(figsize=(7.2, 2.7))
bars = ax.bar([str(f["p"]) for f in fields], best,
              color=["#2e6474"] * 3 + ["#a66b2f"], width=0.55)
ax.axhline(1, color="#a94232", linewidth=1.5, linestyle="--", label="matched rho")
ax.bar_label(bars, fmt="%.2f×", padding=3)
ax.set_ylabel("Direct cold projection / rho Fp")
ax.set_xlabel("Prime field p (last: frozen holdout)")
ax.set_ylim(0, max(best) * 1.18)
ax.legend(frameon=False, loc="upper left")
fig.tight_layout()
fig.savefig(ROOT / "REPORT.svg", format="svg", metadata={"Date": None})
png = ROOT / "REPORT.png"
fig.savefig(png, dpi=180, metadata={"Software": "matplotlib"})
plt.close(fig)

c = canvas.Canvas(str(ROOT / "REPORT.pdf"), pagesize=letter)
c.setTitle("Implicit hashed bases: direct six-slot cost screen")
c.setFont("Helvetica-Bold", 15)
c.drawString(43, 750, "Implicit hashed bases: direct six-slot screen")
c.setFont("Helvetica", 9)
y = 728
for line in [
    "Four ordinary prime-field curves; the final family was held out until the development decision.",
    "Eight public hashed-base seeds and eight coordinate-only sources per curve; no planted scalar.",
    "Exact full-point support and first witnesses independently audited. Cold signed-point rho",
    "recovered and verified the same target log on every curve. Candidate recovered no log.",
    "Cost diagnostic: setup Fp + columns x mean query Fp / exact p_rel; Fp = A + M + S.",
]:
    c.drawString(43, y, line)
    y -= 15
c.drawImage(str(png), 42, 396, width=528, height=198)
c.setFont("Courier-Bold", 8)
c.drawString(43, 376, "p       r       rho Fp    best cold Fp   cold/rho  query/rho")
c.setFont("Courier", 8)
y = 359
orders = {2027: 2069, 8087: 7951, 32003: 31907, 131111: 131267}
for f, ratio in zip(fields, best):
    r = min((r for r in f["replicates"] if r["cold_over_rho"] is not None),
            key=lambda x: x["cold_over_rho"])
    c.drawString(43, y, f"{f['p']:<7} {orders[f['p']]:<7} {f['rho_fp']:<9} {r['cold_fp_projection']:<14,.0f} {ratio:<9.3f} {r['query_only_over_rho']:.3f}")
    y -= 15
y -= 15
c.setFont("Helvetica-Bold", 9)
c.drawString(43, y, "Scoped conclusion")
y -= 17
c.setFont("Helvetica", 9)
for line in [
    "All ratios are favorable best-of-eight component projections, with winner selection omitted.",
    "The direct table takes Theta(n^3) setup/space and Theta(n^3) per query; with n ~ r^(1/6)",
    "and Theta(n) rows, query work is Theta(r^(2/3)/p_rel), before LA and target descent.",
    "This direct fallback is dominated in the toy panel; no growing-size exponent claim follows.",
    "An explicit Boolean tensor contractor and certified relation rank remain unverified.",
    "Candidate peak RSS: 2.51-3.08 MB; holdout independent audit peak: 18.07 MB.",
    "Two earlier rho controls failed and are preserved as invalid benchmark records.",
]:
    c.drawString(43, y, line)
    y -= 15
c.setFont("Helvetica", 8)
c.drawString(43, 39, "Details, raw rows, FactorDB trail, replay receipts and limitations: REPORT.md; 2026-12-22 UTC")
c.save()
png.unlink()
